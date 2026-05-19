#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/physics/detection/contact_manifold.hpp>
#include <vector>

namespace okn::physics {

class RigidBody;

class IslandBuilder {
public:
    auto build_islands(const std::vector<RigidBody*>& bodies,
                       const std::vector<ContactManifold>& contacts)
        -> std::vector<std::vector<RigidBody*>>;
};

} // namespace okn::physics
