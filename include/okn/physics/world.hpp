#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/dynamics/sleep.hpp>
#include <okn/physics/dynamics/island_builder.hpp>
#include <okn/physics/detection/collision_dispatch.hpp>
#include <okn/physics/detection/contact_manifold.hpp>
#include <okn/physics/broadphase/broadphase_sap.hpp>
#include <okn/physics/solver/solver_pgs.hpp>
#include <okn/physics/detection/raycast.hpp>
#include <okn/physics/joints/joint.hpp>
#include <okn/physics/ccd/ccd_toi.hpp>
#include <vector>
#include <memory>

namespace okn::physics {

class PhysicsWorld {
public:
    PhysicsWorld();

    auto create_body(const RigidBody& desc) -> u32;
    void destroy_body(u32 body_id);
    auto get_body(u32 body_id) -> RigidBody*;

    void step(f32 dt);

    void set_gravity(const Vec3& g) { gravity_ = g; }
    auto body_count() const -> usize;

    // Joints
    auto create_joint(const JointDesc& desc) -> Joint*;
    void destroy_joint(Joint* joint);

    // Energy: KE(translational) + KE(rotational) + PE(gravitational)
    [[nodiscard]] auto compute_energy() const -> f32;

    // Raycast against all awake bodies, returns closest hit
    [[nodiscard]] auto raycast(const Vec3& origin, const Vec3& dir, f32 max_dist = 1e30f) const -> RaycastHit;

private:
    std::vector<RigidBody> bodies_;
    std::vector<u32> free_ids_;

    BroadphaseSAP broadphase_;
    CollisionDispatch collision_dispatch_;
    IslandBuilder island_builder_;
    PgsSolver solver_;
    SleepManager sleep_mgr_;

    Vec3 gravity_{0.0f, -9.81f, 0.0f};
    CcdConfig ccd_config_{CcdMode::kConservativeAdvancement};
    std::vector<ContactManifold> prev_contacts_;  // warm-start cache
    std::vector<std::unique_ptr<Joint>> joints_;

    void broadphase_step(std::vector<std::pair<u32, u32>>& pairs);
    void narrowphase_step(const std::vector<std::pair<u32, u32>>& pairs,
                          std::vector<ContactManifold>& contacts);
    void warm_start_contacts(std::vector<ContactManifold>& contacts);
    void cache_contacts(const std::vector<ContactManifold>& contacts);
    void integrate_step(f32 dt, std::vector<ContactManifold>& contacts);
};

} // namespace okn::physics
