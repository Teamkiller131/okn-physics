#include <okn/physics/ccd/ccd_toi.hpp>
#include <okn/physics/detection/gjk.hpp>

#include <algorithm>
#include <cmath>

namespace okn::physics {

CcdToi::CcdToi(const CcdConfig& config)
    : config_(config)
{
}

CcdToi::~CcdToi() = default;

auto CcdToi::compute(const ICollisionShape& /*shape_a*/, const Vec3& pos_a, const Vec3& vel_a,
                     const ICollisionShape& /*shape_b*/, const Vec3& pos_b, const Vec3& vel_b) -> CcdToiResult
{
    if (config_.mode == CcdMode::kNone) {
        return {1.0f, {0.0f, 1.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, false};
    }

    f32 toi = 0.0f;
    const f32 epsilon = config_.toi_epsilon;
    const u32 max_iters = config_.max_iterations;

    for (u32 iter = 0; iter < max_iters; ++iter) {
        const f32 t_remain = 1.0f - toi;
        const Vec3 cur_a{
            pos_a.x + vel_a.x * toi,
            pos_a.y + vel_a.y * toi,
            pos_a.z + vel_a.z * toi
        };
        const Vec3 cur_b{
            pos_b.x + vel_b.x * toi,
            pos_b.y + vel_b.y * toi,
            pos_b.z + vel_b.z * toi
        };

        const Vec3 sep = Vec3{cur_b.x - cur_a.x, cur_b.y - cur_a.y, cur_b.z - cur_a.z};
        const f32 dist_sq = sep.x * sep.x + sep.y * sep.y + sep.z * sep.z;

        if (dist_sq < epsilon * epsilon) {
            if (dist_sq < 1e-12f) {
                return {toi, {0.0f, 1.0f, 0.0f}, cur_a, true};
            }
            const f32 dist = std::sqrt(dist_sq);
            const Vec3 normal{sep.x / dist, sep.y / dist, sep.z / dist};
            return {toi, normal, cur_a, true};
        }

        const f32 rel_vel_mag = std::sqrt(
            (vel_b.x - vel_a.x) * (vel_b.x - vel_a.x) +
            (vel_b.y - vel_a.y) * (vel_b.y - vel_a.y) +
            (vel_b.z - vel_a.z) * (vel_b.z - vel_a.z));

        if (rel_vel_mag < 1e-12f) {
            break;
        }

        toi += std::max(0.0f, (std::sqrt(dist_sq) - epsilon) / rel_vel_mag);

        if (toi >= 1.0f || t_remain < epsilon) {
            break;
        }
    }

    return {1.0f, {0.0f, 1.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, false};
}

auto CcdToi::iterative_advance(const ICollisionShape& shape_a, Vec3& cur_a, const Vec3& vel_a,
                                const ICollisionShape& shape_b, Vec3& cur_b, const Vec3& vel_b,
                                f32 /*start_toi*/) -> CcdToiResult
{
    return compute(shape_a, cur_a, vel_a, shape_b, cur_b, vel_b);
}

} // namespace okn::physics
