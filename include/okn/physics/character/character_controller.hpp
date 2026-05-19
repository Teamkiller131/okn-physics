#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/physics/dynamics/body_desc.hpp>
#include <okn/math/algebra/vec3.hpp>

namespace okn::physics {

class RigidBody;
class PhysicsWorld;

struct CharacterControllerSettings {
    f32 capsule_radius = 0.5f;
    f32 capsule_height = 2.0f;
    f32 max_slope_angle = 45.0f;
    f32 step_height = 0.3f;
    f32 skin_width = 0.01f;
    f32 max_penetration = 0.05f;
};

class CharacterController {
public:
    CharacterController(PhysicsWorld& world, const CharacterControllerSettings& settings = {});
    ~CharacterController();

    auto create(const Vec3& position) -> u32;
    void destroy();
    auto body_id() const -> u32 { return body_id_; }

    void move(const Vec3& displacement);
    auto is_on_ground() const -> bool { return on_ground_; }
    void jump(f32 velocity);
    auto position() const -> Vec3;
    void set_position(const Vec3& pos);

private:
    PhysicsWorld* world_;
    CharacterControllerSettings settings_;
    u32 body_id_ = 0;
    bool on_ground_ = false;
    Vec3 velocity_{};
};

} // namespace okn::physics