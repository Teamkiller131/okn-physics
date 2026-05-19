#pragma once

#include <okn/math/common/types.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <okn/math/geometry/aabb.hpp>
#include <array>
#include <cmath>

namespace okn::physics {

struct RaycastHit {
    okn::math::Vec3 point;
    okn::math::Vec3 normal;
    okn::math::f32 distance;
    okn::math::u32 body_id;
    bool hit = false;
};

[[nodiscard]] inline auto raycast_sphere(const okn::math::Vec3& origin, const okn::math::Vec3& dir,
                                          const okn::math::Vec3& center, okn::math::f32 radius) -> RaycastHit {
    using okn::math::Vec3;
    using okn::math::f32;

    RaycastHit result{};
    result.body_id = 0;

    Vec3 oc = origin - center;
    f32 a = dir.length_sq();
    f32 b = 2.0f * Vec3::dot(oc, dir);
    f32 c = oc.length_sq() - radius * radius;
    f32 disc = b * b - 4.0f * a * c;

    if (disc < 0.0f) {
        return result;
    }

    f32 sqrt_disc = std::sqrt(disc);
    f32 t0 = (-b - sqrt_disc) / (2.0f * a);
    f32 t1 = (-b + sqrt_disc) / (2.0f * a);

    f32 t = -1.0f;
    if (t0 >= 0.0f) {
        t = t0;
    } else if (t1 >= 0.0f) {
        t = t1;
    }

    if (t < 0.0f) {
        return result;
    }

    result.hit = true;
    result.distance = t;
    result.point = origin + dir * t;
    result.normal = (result.point - center).normalized();
    return result;
}

[[nodiscard]] inline auto raycast_aabb(const okn::math::Vec3& origin, const okn::math::Vec3& dir,
                                        const okn::math::Vec3& aabb_min, const okn::math::Vec3& aabb_max) -> RaycastHit {
    using okn::math::Vec3;
    using okn::math::f32;

    RaycastHit result{};
    result.body_id = 0;

    f32 tmin = 0.0f;
    f32 tmax = std::numeric_limits<f32>::max();

    std::array<f32, 3> origins = {origin.x, origin.y, origin.z};
    std::array<f32, 3> dirs = {dir.x, dir.y, dir.z};
    std::array<f32, 3> mins = {aabb_min.x, aabb_min.y, aabb_min.z};
    std::array<f32, 3> maxs = {aabb_max.x, aabb_max.y, aabb_max.z};

    for (int i = 0; i < 3; ++i) {
        if (std::abs(dirs[i]) < 1e-8f) {
            if (origins[i] < mins[i] || origins[i] > maxs[i]) {
                return result;
            }
        } else {
            f32 inv = 1.0f / dirs[i];
            f32 t1 = (mins[i] - origins[i]) * inv;
            f32 t2 = (maxs[i] - origins[i]) * inv;
            if (t1 > t2) {
                std::swap(t1, t2);
            }
            tmin = std::max(tmin, t1);
            tmax = std::min(tmax, t2);
            if (tmin > tmax) {
                return result;
            }
        }
    }

    result.hit = true;
    result.distance = tmin;
    result.point = origin + dir * tmin;

    Vec3 center = (aabb_min + aabb_max) * 0.5f;
    Vec3 extents = (aabb_max - aabb_min) * 0.5f;
    Vec3 local_pt = result.point - center;
    Vec3 abs_local(static_cast<f32>(std::abs(local_pt.x)),
                    static_cast<f32>(std::abs(local_pt.y)),
                    static_cast<f32>(std::abs(local_pt.z)));
    Vec3 face_dist(
        extents.x - abs_local.x,
        extents.y - abs_local.y,
        extents.z - abs_local.z
    );

    if (face_dist.x <= face_dist.y && face_dist.x <= face_dist.z) {
        result.normal = Vec3(local_pt.x > 0.0f ? 1.0f : -1.0f, 0.0f, 0.0f);
    } else if (face_dist.y <= face_dist.x && face_dist.y <= face_dist.z) {
        result.normal = Vec3(0.0f, local_pt.y > 0.0f ? 1.0f : -1.0f, 0.0f);
    } else {
        result.normal = Vec3(0.0f, 0.0f, local_pt.z > 0.0f ? 1.0f : -1.0f);
    }

    return result;
}

} // namespace okn::physics
