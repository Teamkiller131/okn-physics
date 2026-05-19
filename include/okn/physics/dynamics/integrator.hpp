#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <vector>

namespace okn::physics {

inline void integrate_bodies(std::vector<RigidBody*>& island, f32 dt) {
    for (auto* body : island) {
        if (body) {
            body->integrate(dt);
        }
    }
}

inline void clear_forces(RigidBody& body) {
    body.force_accumulator = Vec3::zero();
    body.torque_accumulator = Vec3::zero();
}

} // namespace okn::physics
