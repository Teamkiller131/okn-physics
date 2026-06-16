#pragma once

#include <memory>
#include <okn/physics/api/physics_world.hpp>

namespace okn::physics {

// Construct a physics world backed by the Jolt Physics engine. All Jolt usage is
// confined to the implementation .cpp; this declaration stays third-party-free.
[[nodiscard]] auto make_jolt_physics_world() -> std::unique_ptr<IPhysicsWorld>;

} // namespace okn::physics
