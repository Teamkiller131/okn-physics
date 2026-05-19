#pragma once

#include <okn/math/common/types.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <okn/math/algebra/quat.hpp>
#include <okn/math/geometry/aabb.hpp>
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <limits>

namespace okn::physics {

[[nodiscard]] inline auto sat_intersect(const std::vector<okn::math::Vec3>& verts_a, const okn::math::Vec3& pos_a, const okn::math::Quat& rot_a,
                                         const std::vector<okn::math::Vec3>& verts_b, const okn::math::Vec3& pos_b, const okn::math::Quat& rot_b,
                                         okn::math::Vec3& out_normal, okn::math::f32& out_penetration) -> bool {
    using okn::math::Vec3;
    using okn::math::f32;

    if (verts_a.empty() || verts_b.empty()) {
        return false;
    }

    auto make_rot_mat = [](f32 qx, f32 qy, f32 qz, f32 qw) -> std::array<f32, 9> {
        f32 xx = qx * qx;
        f32 yy = qy * qy;
        f32 zz = qz * qz;
        f32 xy = qx * qy;
        f32 xz = qx * qz;
        f32 yz = qy * qz;
        f32 wx = qw * qx;
        f32 wy = qw * qy;
        f32 wz = qw * qz;
        return {
            1.0f - 2.0f * (yy + zz), 2.0f * (xy - wz),           2.0f * (xz + wy),
            2.0f * (xy + wz),         1.0f - 2.0f * (xx + zz),   2.0f * (yz - wx),
            2.0f * (xz - wy),         2.0f * (yz + wx),           1.0f - 2.0f * (xx + yy)
        };
    };

    auto ra = make_rot_mat(rot_a.x, rot_a.y, rot_a.z, rot_a.w);
    auto rb = make_rot_mat(rot_b.x, rot_b.y, rot_b.z, rot_b.w);

    auto rotate = [](const std::array<f32, 9>& rm, const Vec3& v, const Vec3& p) -> Vec3 {
        return Vec3(
            rm[0] * v.x + rm[1] * v.y + rm[2] * v.z + p.x,
            rm[3] * v.x + rm[4] * v.y + rm[5] * v.z + p.y,
            rm[6] * v.x + rm[7] * v.y + rm[8] * v.z + p.z
        );
    };

    std::vector<Vec3> world_a;
    world_a.reserve(verts_a.size());
    for (const auto& v : verts_a) {
        world_a.push_back(rotate(ra, v, pos_a));
    }

    std::vector<Vec3> world_b;
    world_b.reserve(verts_b.size());
    for (const auto& v : verts_b) {
        world_b.push_back(rotate(rb, v, pos_b));
    }

    auto compute_edges = [](const std::vector<Vec3>& verts) -> std::vector<Vec3> {
        std::vector<Vec3> edges;
        if (verts.size() < 2) return edges;
        for (size_t i = 0; i < verts.size(); ++i) {
            Vec3 e = verts[(i + 1) % verts.size()] - verts[i];
            edges.push_back(e);
        }
        return edges;
    };

    auto edges_a = compute_edges(world_a);
    auto edges_b = compute_edges(world_b);

    auto face_normals_from_edges = [](const std::vector<Vec3>& edges) -> std::vector<Vec3> {
        std::vector<Vec3> normals;
        for (size_t i = 0; i < edges.size(); ++i) {
            for (size_t j = i + 1; j < edges.size(); ++j) {
                Vec3 n = Vec3::cross(edges[i], edges[j]);
                f32 len_sq = n.length_sq();
                if (len_sq > 1e-8f) {
                    normals.push_back(n / std::sqrt(len_sq));
                }
            }
        }
        return normals;
    };

    auto cross_edges = [](const std::vector<Vec3>& ea, const std::vector<Vec3>& eb) -> std::vector<Vec3> {
        std::vector<Vec3> axes;
        for (const auto& e1 : ea) {
            for (const auto& e2 : eb) {
                Vec3 axis = Vec3::cross(e1, e2);
                f32 len_sq = axis.length_sq();
                if (len_sq > 1e-8f) {
                    axes.push_back(axis / std::sqrt(len_sq));
                }
            }
        }
        return axes;
    };

    std::vector<Vec3> face_normals_a = face_normals_from_edges(edges_a);
    std::vector<Vec3> face_normals_b = face_normals_from_edges(edges_b);
    std::vector<Vec3> edge_cross_axes = cross_edges(edges_a, edges_b);

    std::vector<Vec3> axes = edges_a;
    axes.insert(axes.end(), edges_b.begin(), edges_b.end());
    axes.insert(axes.end(), face_normals_a.begin(), face_normals_a.end());
    axes.insert(axes.end(), face_normals_b.begin(), face_normals_b.end());
    axes.insert(axes.end(), edge_cross_axes.begin(), edge_cross_axes.end());

    for (auto& axis : axes) {
        f32 len = axis.length();
        if (len < 1e-10f) continue;
        axis = axis / len;
    }

    f32 min_separation = std::numeric_limits<f32>::max();
    Vec3 best_axis = Vec3::up();

    for (const auto& axis : axes) {
        f32 min_a = std::numeric_limits<f32>::max();
        f32 max_a = -std::numeric_limits<f32>::max();
        for (const auto& v : world_a) {
            f32 proj = Vec3::dot(v, axis);
            min_a = std::min(min_a, proj);
            max_a = std::max(max_a, proj);
        }

        f32 min_b = std::numeric_limits<f32>::max();
        f32 max_b = -std::numeric_limits<f32>::max();
        for (const auto& v : world_b) {
            f32 proj = Vec3::dot(v, axis);
            min_b = std::min(min_b, proj);
            max_b = std::max(max_b, proj);
        }

        if (max_a < min_b || max_b < min_a) {
            return false;
        }

        f32 overlap = std::min(max_a, max_b) - std::max(min_a, min_b);
        if (overlap < min_separation) {
            min_separation = overlap;
            best_axis = axis;
        }
    }

    Vec3 center_a = world_a[0];
    for (size_t i = 1; i < world_a.size(); ++i) center_a = center_a + world_a[i];
    center_a = center_a * (1.0f / static_cast<f32>(world_a.size()));

    Vec3 center_b = world_b[0];
    for (size_t i = 1; i < world_b.size(); ++i) center_b = center_b + world_b[i];
    center_b = center_b * (1.0f / static_cast<f32>(world_b.size()));

    Vec3 diff = center_b - center_a;
    if (Vec3::dot(best_axis, diff) < 0.0f) {
        best_axis = -best_axis;
    }

    out_normal = best_axis;
    out_penetration = min_separation;
    return true;
}

} // namespace okn::physics
