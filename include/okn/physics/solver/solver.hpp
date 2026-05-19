#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/physics/detection/contact_manifold.hpp>
#include <vector>

namespace okn::physics {

class RigidBody;

class ISolver {
public:
    virtual ~ISolver() = default;
    virtual void solve(const std::vector<RigidBody*>& island,
                       std::vector<ContactManifold>& contacts, f32 dt) = 0;
};

} // namespace okn::physics
