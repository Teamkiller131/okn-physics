#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/physics/ccd/ccd_config.hpp>
#include <okn/physics/ccd/ccd_toi.hpp>

#include <vector>

namespace okn::physics {

struct CcdBody {
    u32 body_id = 0;
    Vec3 position{0.0f, 0.0f, 0.0f};
    Vec3 velocity{0.0f, 0.0f, 0.0f};
    bool needs_ccd = true;
};

struct CcdPair {
    u32 body_a = 0;
    u32 body_b = 0;
    f32 toi = 1.0f;
};

class CcdDispatch {
public:
    explicit CcdDispatch(const CcdConfig& config);
    ~CcdDispatch();

    auto register_body(u32 id, const Vec3& pos, const Vec3& vel, bool ccd_needed) -> void;
    auto unregister_body(u32 id) -> void;
    auto update_body(u32 id, const Vec3& pos, const Vec3& vel) -> void;

    auto find_collisions(float dt) -> std::vector<CcdPair>;
    auto pair_count() const -> std::size_t { return pairs_.size(); }
    auto body_count() const -> std::size_t { return bodies_.size(); }

private:
    CcdConfig config_;
    CcdToi toi_;
    std::vector<CcdBody> bodies_;
    std::vector<CcdPair> pairs_;

    auto find_body(u32 id) -> CcdBody*;
};

} // namespace okn::physics
