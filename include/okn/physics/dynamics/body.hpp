#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/math/algebra/quat.hpp>
#include <okn/math/geometry/aabb.hpp>

namespace okn::physics {

class RigidBody {
public:
    RigidBody();

    Vec3 position{};
    okn::math::Quat rotation{0.0f, 0.0f, 0.0f, 1.0f};
    Vec3 linear_velocity{};
    Vec3 angular_velocity{};
    Vec3 force_accumulator{};
    Vec3 torque_accumulator{};

    f32 mass = 1.0f;
    f32 inv_mass = 1.0f;
    Vec3 inertia_tensor{1.0f, 1.0f, 1.0f};
    Vec3 inv_inertia_tensor{1.0f, 1.0f, 1.0f};

    BodyType type = BodyType::kDynamic;
    PhysicsMaterial material{};
    f32 sleep_timer = 0.0f;
    bool asleep = false;

    u32 body_id = 0;
    u32 collision_mask = 0xFFFFFFFF;
    u32 collision_group = 0;
    bool ccd_enabled = false;  // continuous collision detection for fast bodies

    void integrate(f32 dt);
    void apply_force(const Vec3& force, const Vec3& point);
    void apply_impulse(const Vec3& impulse, const Vec3& point);
    void set_shape(ICollisionShape* shape);
    [[nodiscard]] auto get_shape() const -> ICollisionShape* { return shape_; }
    [[nodiscard]] auto world_aabb() const -> okn::math::Aabb;

private:
    ICollisionShape* shape_ = nullptr;
};

} // namespace okn::physics
