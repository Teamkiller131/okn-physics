#include <okn/physics/joints/joint.hpp>
#include <okn/physics/world.hpp>

namespace okn::physics {

Joint::Joint(PhysicsWorld& world, const JointDesc& desc)
    : world_(&world), desc_(desc), body_a_(desc.body_a), body_b_(desc.body_b) {}

Joint::~Joint() = default;

} // namespace okn::physics