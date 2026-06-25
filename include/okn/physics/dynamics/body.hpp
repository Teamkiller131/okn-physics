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
    // Layer filtering: collision_group is this body's layer index (0..31); two bodies
    // collide only if each one's mask includes the other's group bit. Default group 0
    // + all-ones mask = collides with everything.
    u32 collision_mask = 0xFFFFFFFF;
    u32 collision_group = 0;
    bool ccd_enabled = false;  // continuous collision detection for fast bodies
    bool is_sensor = false;    // trigger volume: detects overlaps (Enter/Stay/Exit contact
                               // events) but exerts no collision response (no impulse).
                               // Caveats: a STATIC sensor loses contact with a body once it
                               // falls asleep (Jolt) and reports a phantom Exit while the body
                               // is still inside — set allow_sleep=false on bodies that must
                               // stay tracked at rest in a trigger. Destroying a body
                               // mid-overlap does not emit a final Exit.
    bool allow_sleep = true;   // false keeps a resting body simulating (and trigger-tracked)

    void apply_force(const Vec3& force, const Vec3& point);
    void apply_impulse(const Vec3& impulse, const Vec3& point);
    void set_shape(ICollisionShape* shape);
    [[nodiscard]] auto get_shape() const -> ICollisionShape* { return shape_; }

private:
    ICollisionShape* shape_ = nullptr;
};

} // namespace okn::physics
