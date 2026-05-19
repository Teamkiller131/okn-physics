#pragma once

#include <okn/math/common/types.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <okn/math/geometry/aabb.hpp>
#include <array>
#include <cmath>

namespace okn::physics {

struct SweepHit {
    okn::math::Vec3 point;
    okn::math::Vec3 normal;
    okn::math::f32 time;
    bool hit = false;
};

[[nodiscard]] inline auto sweep_sphere_sphere(const okn::math::Vec3& pos_a, okn::math::f32 r_a,
                                                const okn::math::Vec3& vel_a,
                                                const okn::math::Vec3& pos_b, okn::math::f32 r_b,
                                                const okn::math::Vec3& vel_b) -> SweepHit {
    using okn::math::Vec3;
    using okn::math::f32;

    SweepHit result{};

    Vec3 rel_pos = pos_a - pos_b;
    Vec3 rel_vel = vel_a - vel_b;
    f32 sum_r = r_a + r_b;

    f32 a_coeff = rel_vel.length_sq();
    if (a_coeff < 1e-10f) {
        result.hit = (rel_pos.length_sq() <= sum_r * sum_r);
        result.time = 0.0f;
        result.point = pos_a;
        result.normal = rel_pos.length_sq() > 1e-10f ? rel_pos.normalized() : Vec3::up();
        return result;
    }

    f32 b_coeff = 2.0f * Vec3::dot(rel_pos, rel_vel);
    f32 c_coeff = rel_pos.length_sq() - sum_r * sum_r;

    f32 disc = b_coeff * b_coeff - 4.0f * a_coeff * c_coeff;
    if (disc < 0.0f) {
        return result;
    }

    f32 sqrt_disc = std::sqrt(disc);
    f32 t0 = (-b_coeff - sqrt_disc) / (2.0f * a_coeff);
    f32 t1 = (-b_coeff + sqrt_disc) / (2.0f * a_coeff);

    f32 t = -1.0f;
    if (t0 >= 0.0f && t0 <= 1.0f) {
        t = t0;
    } else if (t1 >= 0.0f && t1 <= 1.0f) {
        t = t1;
    }

    if (t < 0.0f) {
        return result;
    }

    result.hit = true;
    result.time = t;
    result.point = pos_a + vel_a * t;
    result.normal = (result.point - (pos_b + vel_b * t)).normalized();
    return result;
}

[[nodiscard]] inline auto sweep_sphere_aabb(const okn::math::Vec3& pos, okn::math::f32 radius,
                                              const okn::math::Vec3& vel,
                                              const okn::math::Aabb& aabb) -> SweepHit {
    using okn::math::Vec3;
    using okn::math::f32;

    SweepHit result{};
    result.time = std::numeric_limits<f32>::max();

    okn::math::Aabb expanded(aabb.min - Vec3(radius, radius, radius),
                              aabb.max + Vec3(radius, radius, radius));

    std::array<f32, 3> origins = {pos.x, pos.y, pos.z};
    std::array<f32, 3> dirs = {vel.x, vel.y, vel.z};
    std::array<f32, 3> mins = {expanded.min.x, expanded.min.y, expanded.min.z};
    std::array<f32, 3> maxs = {expanded.max.x, expanded.max.y, expanded.max.z};

    f32 tmin = 0.0f;
    f32 tmax = 1.0f;

    for (int i = 0; i < 3; ++i) {
        if (std::abs(dirs[i]) < 1e-10f) {
            if (origins[i] < mins[i] || origins[i] > maxs[i]) {
                return result;
            }
        } else {
            f32 inv = 1.0f / dirs[i];
            f32 t1 = (mins[i] - origins[i]) * inv;
            f32 t2 = (maxs[i] - origins[i]) * inv;
            if (t1 > t2) std::swap(t1, t2);
            tmin = std::max(tmin, t1);
            tmax = std::min(tmax, t2);
            if (tmin > tmax) return result;
        }
    }

    result.hit = true;
    result.time = tmin;
    result.point = pos + vel * tmin;

    Vec3 center = (aabb.min + aabb.max) * 0.5f;
    Vec3 local_pt = result.point - center;
    Vec3 abs_local(static_cast<f32>(std::abs(local_pt.x)),
                    static_cast<f32>(std::abs(local_pt.y)),
                    static_cast<f32>(std::abs(local_pt.z)));
    Vec3 extents = (aabb.max - aabb.min) * 0.5f;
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
