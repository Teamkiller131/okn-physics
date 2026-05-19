#pragma once

#include <okn/math/common/types.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <okn/math/geometry/aabb.hpp>
#include <cmath>
#include <algorithm>

namespace okn::physics {

[[nodiscard]] inline auto overlap_sphere_sphere(const okn::math::Vec3& c1, okn::math::f32 r1,
                                                  const okn::math::Vec3& c2, okn::math::f32 r2) -> bool {
    using okn::math::f32;
    f32 dist_sq = okn::math::Vec3::distance_sq(c1, c2);
    f32 sum_r = r1 + r2;
    return dist_sq <= sum_r * sum_r;
}

[[nodiscard]] inline auto overlap_aabb_aabb(const okn::math::Aabb& a, const okn::math::Aabb& b) -> bool {
    return a.intersects(b);
}

[[nodiscard]] inline auto overlap_sphere_aabb(const okn::math::Vec3& center, okn::math::f32 radius,
                                                const okn::math::Aabb& aabb) -> bool {
    using okn::math::Vec3;
    using okn::math::f32;

    Vec3 closest(
        std::clamp(center.x, aabb.min.x, aabb.max.x),
        std::clamp(center.y, aabb.min.y, aabb.max.y),
        std::clamp(center.z, aabb.min.z, aabb.max.z)
    );

    f32 dist_sq = Vec3::distance_sq(center, closest);
    return dist_sq <= radius * radius;
}

} // namespace okn::physics
