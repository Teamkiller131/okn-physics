#include <okn/physics/detection/epa.hpp>
#include <cmath>
#include <algorithm>
#include <array>

namespace okn::physics {

using okn::math::Vec3;
using okn::math::f32;
using okn::math::u32;

namespace {

constexpr f32 kEpaEpsilon = 1e-4f;
constexpr u32 kMaxEpaIterations = 64;

struct EpaFace {
    u32 a;
    u32 b;
    u32 c;
    Vec3 normal;
    f32 distance;
};

struct EpaPolytope {
    std::vector<Vec3> vertices;
    std::vector<EpaFace> faces;
};

[[nodiscard]] auto compute_face_normal(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& interior) -> Vec3 {
    Vec3 ab = b - a;
    Vec3 ac = c - a;
    Vec3 n = Vec3::cross(ab, ac);
    if (Vec3::dot(n, interior - a) > 0.0f) {
        n = -n;
    }
    f32 len = n.length();
    if (len < 1e-10f) {
        return Vec3::up();
    }
    return n / len;
}

auto build_initial_polytope(const std::vector<Vec3>& simplex_points) -> EpaPolytope {
    EpaPolytope polytope;

    if (simplex_points.size() < 4) {
        return polytope;
    }

    Vec3 a = simplex_points[0];
    Vec3 b = simplex_points[1];
    Vec3 c = simplex_points[2];
    Vec3 d = simplex_points[3];

    polytope.vertices = {a, b, c, d};

    Vec3 center = (a + b + c + d) * 0.25f;

    polytope.faces.push_back({0, 1, 2, compute_face_normal(a, b, c, center), 0.0f});
    polytope.faces.push_back({0, 3, 1, compute_face_normal(a, d, b, center), 0.0f});
    polytope.faces.push_back({0, 2, 3, compute_face_normal(a, c, d, center), 0.0f});
    polytope.faces.push_back({1, 3, 2, compute_face_normal(b, d, c, center), 0.0f});

    for (auto& face : polytope.faces) {
        face.distance = std::abs(Vec3::dot(face.normal, polytope.vertices[face.a]));
    }

    return polytope;
}

struct EpaEdge {
    u32 a;
    u32 b;
};

} // namespace

auto EpaDetector::compute_penetration(const std::vector<Vec3>& gjk_simplex,
                                       const GjkDetector::ShapeData& shape_a,
                                       const GjkDetector::ShapeData& shape_b) -> ContactManifold {
    ContactManifold manifold;

    if (gjk_simplex.size() < 4) {
        return manifold;
    }

    EpaPolytope polytope = build_initial_polytope(gjk_simplex);

    if (polytope.vertices.empty() || polytope.faces.empty()) {
        return manifold;
    }

    Vec3 origin(0.0f, 0.0f, 0.0f);

    for (u32 iter = 0; iter < kMaxEpaIterations; ++iter) {
        u32 closest_face_idx = 0;
        f32 min_dist = polytope.faces[0].distance;
        for (u32 i = 1; i < polytope.faces.size(); ++i) {
            if (polytope.faces[i].distance < min_dist) {
                min_dist = polytope.faces[i].distance;
                closest_face_idx = i;
            }
        }

        const EpaFace& closest_face = polytope.faces[closest_face_idx];
        Vec3 search_dir = closest_face.normal;

        Vec3 world_a = shape_a.support(search_dir);
        Vec3 world_b = shape_b.support(-search_dir);
        Vec3 minkowski_pt(world_a.x - world_b.x, world_a.y - world_b.y, world_a.z - world_b.z);

        f32 support_dist = Vec3::dot(minkowski_pt, search_dir);

        if (support_dist - min_dist < kEpaEpsilon) {
            f32 penetration = min_dist;
            Vec3 contact_normal = search_dir;

            Vec3 contact_point = world_b + contact_normal * (Vec3::dot(world_a - world_b, contact_normal) * 0.5f);

            ContactPoint cp;
            cp.position = contact_point;
            cp.normal = contact_normal;
            cp.penetration = penetration;
            cp.accumulated_normal_impulse = 0.0f;
            cp.accumulated_tangent_impulse = 0.0f;
            manifold.points.push_back(cp);

            return manifold;
        }

        u32 new_idx = static_cast<u32>(polytope.vertices.size());
        polytope.vertices.push_back(minkowski_pt);

        std::vector<EpaFace> new_faces;
        std::vector<EpaEdge> edges;

        for (u32 i = 0; i < polytope.faces.size(); ++i) {
            const EpaFace& face = polytope.faces[i];
            Vec3 face_center = (polytope.vertices[face.a] + polytope.vertices[face.b] + polytope.vertices[face.c]) * (1.0f / 3.0f);
            Vec3 to_new = minkowski_pt - face_center;

            if (Vec3::dot(face.normal, to_new) < 0.0f) {
                edges.push_back({face.a, face.b});
                edges.push_back({face.b, face.c});
                edges.push_back({face.c, face.a});
            } else {
                new_faces.push_back(face);
            }
        }

        for (u32 i = 0; i < edges.size(); ++i) {
            for (u32 j = i + 1; j < edges.size(); ++j) {
                if (edges[i].a == edges[j].b && edges[i].b == edges[j].a) {
                    edges[i].a = 0xFFFFFFFF;
                    edges[i].b = 0xFFFFFFFF;
                    edges[j].a = 0xFFFFFFFF;
                    edges[j].b = 0xFFFFFFFF;
                }
            }
        }

        Vec3 interior_point = origin;
        if (!polytope.vertices.empty()) {
            interior_point = polytope.vertices[0];
            for (u32 i = 1; i < polytope.vertices.size(); ++i) {
                interior_point = interior_point + polytope.vertices[i];
            }
            interior_point = interior_point * (1.0f / static_cast<f32>(polytope.vertices.size()));
        }

        for (const auto& edge : edges) {
            if (edge.a == 0xFFFFFFFF) {
                continue;
            }

            EpaFace new_face;
            new_face.a = edge.a;
            new_face.b = edge.b;
            new_face.c = new_idx;
            new_face.normal = compute_face_normal(
                polytope.vertices[edge.a], polytope.vertices[edge.b], minkowski_pt, interior_point);
            new_face.distance = std::abs(Vec3::dot(new_face.normal, polytope.vertices[edge.a]));
            new_faces.push_back(new_face);
        }

        polytope.faces = std::move(new_faces);
    }

    return manifold;
}

} // namespace okn::physics
