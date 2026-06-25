#pragma once

// Pure-virtual physics world interface. Backend-agnostic: a native okn solver or a
// third-party engine (Jolt) can implement it. No third-party headers here (per the
// engine's interface/impl rule); all backend includes live in the .cpp layer.

#include <okn/physics/physics_types.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/detection/raycast.hpp>
#include <okn/math/algebra/quat.hpp>
#include <vector>

namespace okn::physics {

// Phase of a contact. Regular (non-sensor) collisions report only Enter — the
// began-touching event games use for impacts/scoring (backward compatible). A body
// flagged is_sensor (a trigger volume) reports the full lifecycle: Enter when an
// overlap begins, Stay each step it persists, Exit when it ends.
enum class ContactPhase { Enter, Stay, Exit };

// A pair of bodies whose contact changed during a step. `phase` is Enter for any
// began-touching pair; Stay/Exit are emitted only when at least one body is a sensor.
// Returned by drain_contacts(); use it for impact sounds, scoring, damage, triggers.
struct ContactEvent {
    u32 body_a = 0;
    u32 body_b = 0;
    ContactPhase phase = ContactPhase::Enter;
};

// Constraint between two bodies. Anchors/axes are in WORLD space at creation time.
struct JointDesc {
    u32 body_a = 0;
    u32 body_b = 0;
    JointType type = JointType::kFixed;
    Vec3 anchor{};                       // shared world-space pivot (ball/hinge/slider/distance)
    Vec3 axis{1.0f, 0.0f, 0.0f};         // world-space axis (hinge rotation / slider translation)
    f32 min_limit = 0.0f;                // hinge: min angle (rad); slider/distance: min length
    f32 max_limit = 0.0f;                // hinge: max angle (rad); slider/distance: max length
    bool disable_collision = false;      // skip collision between the two jointed bodies
};

// Collision shape for a character controller. Capsule (rounded ends) is the general
// 3D default — it slides over small obstacles. Box (flat bottom) lands stably on
// ledges and matches tile/sprite collision — the right pick for precise 2D games.
enum class CharacterShape { Capsule, Box };

// A kinematic character controller: moves with collide-and-slide, auto-steps small
// ledges, and clamps to walkable slopes. The caller owns the velocity — integrate
// your own gravity/jump and read is_grounded each frame. The collider spans
// half_height + radius above and below `position` (so `position` is its center);
// for a Box, radius is also the half-width/half-depth.
struct CharacterDesc {
    Vec3 position{};
    f32 radius = 0.5f;        // capsule/box radius (half-width); box half-extent on X/Z
    f32 half_height = 0.5f;   // half-height of the cylindrical (capsule) / straight (box) part
    f32 max_slope = 0.873f;   // walkable slope limit (radians); ~50 degrees
    f32 step_height = 0.3f;   // auto step-up height (Jolt walk-stairs)
    bool plane_2d = false;    // lock motion to the Z=0 XY plane (2D games)
    CharacterShape shape = CharacterShape::Capsule;
};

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

    // Body pairs that started touching since the last call (the buffer is cleared on
    // read). Accumulated during step(); poll it once per frame.
    [[nodiscard]] virtual auto drain_contacts() -> std::vector<ContactEvent> = 0;

    // ── Body control (forces/impulses act on the next step; the rest are immediate) ──
    virtual void apply_force(u32 body_id, const Vec3& force) = 0;
    virtual void apply_force_at(u32 body_id, const Vec3& force, const Vec3& world_point) = 0;
    virtual void apply_torque(u32 body_id, const Vec3& torque) = 0;
    virtual void apply_impulse(u32 body_id, const Vec3& impulse) = 0;
    virtual void apply_impulse_at(u32 body_id, const Vec3& impulse, const Vec3& world_point) = 0;
    virtual void set_linear_velocity(u32 body_id, const Vec3& velocity) = 0;
    virtual void set_angular_velocity(u32 body_id, const Vec3& velocity) = 0;
    virtual void set_transform(u32 body_id, const Vec3& position, const okn::math::Quat& rotation) = 0;

    // ── Joints / constraints ──
    // Connect two bodies. Returns an opaque joint id (0 on failure).
    virtual auto create_joint(const JointDesc& desc) -> u32 = 0;
    virtual void destroy_joint(u32 joint_id) = 0;

    // ── Character controller (kinematic capsule) ──
    virtual auto create_character(const CharacterDesc& desc) -> u32 = 0;
    virtual void destroy_character(u32 character_id) = 0;
    // Move with `velocity` for `dt`: collide-and-slide, auto-step small ledges, and
    // clamp to walkable slopes. The caller integrates gravity/jump into `velocity`.
    virtual void character_move(u32 character_id, const Vec3& velocity, f32 dt) = 0;
    [[nodiscard]] virtual auto character_position(u32 character_id) const -> Vec3 = 0;
    virtual void character_set_position(u32 character_id, const Vec3& position) = 0;
    [[nodiscard]] virtual auto character_is_grounded(u32 character_id) const -> bool = 0;
    [[nodiscard]] virtual auto character_ground_normal(u32 character_id) const -> Vec3 = 0;
};

} // namespace okn::physics
