#include <okn/physics/shapes/hull.hpp>
#include <okn/physics/physics_types.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <array>

namespace okn::physics {

static constexpr f32 kEpsilon = 1e-8f;
static constexpr f32 kPi = 3.14159265358979323846f;

namespace {

auto build_convex_hull_faces(const std::vector<Vec3>& points) -> std::vector<std::array<u32, 3>> {
    u32 n = static_cast<u32>(points.size());
    if (n < 4) {
        return {};
    }

    std::vector<std::array<u32, 3>> faces;

    for (u32 i = 0; i < n; ++i) {
        for (u32 j = i + 1; j < n; ++j) {
            for (u32 k = j + 1; k < n; ++k) {
                Vec3 ab = points[j] - points[i];
                Vec3 ac = points[k] - points[i];
                Vec3 nrm = Vec3::cross(ab, ac);

                if (nrm.length_sq() < kEpsilon) {
                    continue;
                }

                bool all_neg = true;
                bool all_pos = true;

                for (u32 p = 0; p < n; ++p) {
                    if (p == i || p == j || p == k) {
                        continue;
                    }
                    Vec3 ap = points[p] - points[i];
                    f32 d = Vec3::dot(nrm, ap);
                    if (d > kEpsilon) {
                        all_neg = false;
                    }
                    if (d < -kEpsilon) {
                        all_pos = false;
                    }
                    if (!all_neg && !all_pos) {
                        break;
                    }
                }

                if (all_neg || all_pos) {
                    if (all_pos) {
                        faces.push_back({i, j, k});
                    } else {
                        faces.push_back({i, k, j});
                    }
                }
            }
        }
    }

    return faces;
}

} // namespace

Hull::Hull() : points_() {}

Hull::Hull(std::vector<Vec3> points) : points_(std::move(points)) {}

auto Hull::type_id() const -> u32 {
    return static_cast<u32>(ShapeType::kHull);
}

auto Hull::volume() const -> f32 {
    if (points_.size() < 4) {
        return 0.0f;
    }

    auto faces = build_convex_hull_faces(points_);
    if (faces.empty()) {
        return 0.0f;
    }

    f32 vol = 0.0f;
    for (const auto& face : faces) {
        const Vec3& v0 = points_[face[0]];
        const Vec3& v1 = points_[face[1]];
        const Vec3& v2 = points_[face[2]];
        f32 tetra = Vec3::dot(v0, Vec3::cross(v1, v2));
        vol += tetra;
    }

    return std::abs(vol) / 6.0f;
}

auto Hull::inertia_tensor(f32 mass) const -> Vec3 {
    if (points_.empty()) {
        return Vec3::zero();
    }

    Vec3 mn(std::numeric_limits<f32>::max(),
            std::numeric_limits<f32>::max(),
            std::numeric_limits<f32>::max());
    Vec3 mx(-std::numeric_limits<f32>::max(),
            -std::numeric_limits<f32>::max(),
            -std::numeric_limits<f32>::max());

    for (const auto& p : points_) {
        if (p.x < mn.x) mn.x = p.x;
        if (p.y < mn.y) mn.y = p.y;
        if (p.z < mn.z) mn.z = p.z;
        if (p.x > mx.x) mx.x = p.x;
        if (p.y > mx.y) mx.y = p.y;
        if (p.z > mx.z) mx.z = p.z;
    }

    f32 hx = (mx.x - mn.x) * 0.5f;
    f32 hy = (mx.y - mn.y) * 0.5f;
    f32 hz = (mx.z - mn.z) * 0.5f;

    f32 aabb_vol = 8.0f * hx * hy * hz;
    f32 hull_vol = volume();
    f32 ratio = (aabb_vol > kEpsilon) ? (hull_vol / aabb_vol) : 1.0f;

    f32 m3 = mass * ratio / 3.0f;
    return {
        m3 * (hy * hy + hz * hz),
        m3 * (hx * hx + hz * hz),
        m3 * (hx * hx + hy * hy)
    };
}

auto Hull::support_point(const Vec3& direction) const -> Vec3 {
    if (points_.empty()) {
        return Vec3::zero();
    }

    f32 best_dot = -std::numeric_limits<f32>::max();
    u32 best_idx = 0;

    for (u32 i = 0; i < static_cast<u32>(points_.size()); ++i) {
        f32 d = Vec3::dot(points_[i], direction);
        if (d > best_dot) {
            best_dot = d;
            best_idx = i;
        }
    }

    return points_[best_idx];
}

auto Hull::aabb() const -> Aabb {
    if (points_.empty()) {
        return Aabb(Vec3::zero(), Vec3::zero());
    }

    Vec3 mn(std::numeric_limits<f32>::max(),
            std::numeric_limits<f32>::max(),
            std::numeric_limits<f32>::max());
    Vec3 mx(-std::numeric_limits<f32>::max(),
            -std::numeric_limits<f32>::max(),
            -std::numeric_limits<f32>::max());

    for (const auto& p : points_) {
        if (p.x < mn.x) mn.x = p.x;
        if (p.y < mn.y) mn.y = p.y;
        if (p.z < mn.z) mn.z = p.z;
        if (p.x > mx.x) mx.x = p.x;
        if (p.y > mx.y) mx.y = p.y;
        if (p.z > mx.z) mx.z = p.z;
    }

    return Aabb(mn, mx);
}

auto Hull::set_points(std::vector<Vec3> pts) -> void {
    points_ = std::move(pts);
}

auto Hull::from_cloud(const std::vector<Vec3>& point_cloud) -> Hull {
    if (point_cloud.size() < 4) {
        return Hull(point_cloud);
    }

    auto faces = build_convex_hull_faces(point_cloud);
    if (faces.empty()) {
        return Hull(point_cloud);
    }

    std::vector<bool> on_hull(point_cloud.size(), false);
    for (const auto& f : faces) {
        on_hull[f[0]] = true;
        on_hull[f[1]] = true;
        on_hull[f[2]] = true;
    }

    std::vector<Vec3> hull_pts;
    hull_pts.reserve(point_cloud.size());
    for (u32 i = 0; i < static_cast<u32>(point_cloud.size()); ++i) {
        if (on_hull[i]) {
            hull_pts.push_back(point_cloud[i]);
        }
    }

    return Hull(std::move(hull_pts));
}

} // namespace okn::physics
