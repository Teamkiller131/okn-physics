#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/physics/ccd/ccd_config.hpp>

namespace okn::physics {

struct CcdToiResult {
    f32 toi = 1.0f;
    Vec3 hit_normal{0.0f, 1.0f, 0.0f};
    Vec3 hit_point{0.0f, 0.0f, 0.0f};
    bool hit = false;
};

class CcdToi {
public:
    explicit CcdToi(const CcdConfig& config);
    ~CcdToi();

    auto compute(const ICollisionShape& shape_a, const Vec3& pos_a, const Vec3& vel_a,
                 const ICollisionShape& shape_b, const Vec3& pos_b, const Vec3& vel_b) -> CcdToiResult;

    void set_config(const CcdConfig& config) { config_ = config; }
    [[nodiscard]] auto config() const -> const CcdConfig& { return config_; }

private:
    CcdConfig config_;

    auto iterative_advance(const ICollisionShape& shape_a, Vec3& cur_a, const Vec3& vel_a,
                           const ICollisionShape& shape_b, Vec3& cur_b, const Vec3& vel_b,
                           f32 start_toi) -> CcdToiResult;
};

} // namespace okn::physics
