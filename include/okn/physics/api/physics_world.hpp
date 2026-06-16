#pragma once

// Pure-virtual physics world interface. Backend-agnostic: a native okn solver or a
// third-party engine (Jolt) can implement it. No third-party headers here (per the
// engine's interface/impl rule); all backend includes live in the .cpp layer.

#include <okn/physics/physics_types.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/detection/raycast.hpp>

namespace okn::physics {

class IPhysicsWorld {
public:
    virtual ~IPhysicsWorld() = default;

    // Create a body from a descriptor (position, velocity, mass, type, shape,
    // material, ccd flag). Returns an opaque body id owned by the world.
    virtual auto create_body(const RigidBody& desc) -> u32 = 0;
    virtual void destroy_body(u32 body_id) = 0;

    // Returns a pointer to the world's mirror of the body (transform + velocity are
    // refreshed after each step). Null if the id is unknown. The pointer is stable
    // for the lifetime of the body.
    [[nodiscard]] virtual auto get_body(u32 body_id) -> RigidBody* = 0;

    virtual void step(f32 dt) = 0;

    virtual void set_gravity(const Vec3& gravity) = 0;
    [[nodiscard]] virtual auto body_count() const -> usize = 0;

    // Total mechanical energy of the dynamic bodies (translational + rotational KE +
    // gravitational PE), a convenience diagnostic.
    [[nodiscard]] virtual auto compute_energy() const -> f32 = 0;

    // Closest hit against all bodies along the ray.
    [[nodiscard]] virtual auto raycast(const Vec3& origin, const Vec3& dir,
                                       f32 max_dist = 1e30f) const -> RaycastHit = 0;
};

} // namespace okn::physics
