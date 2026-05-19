#pragma once
#include <okn/physics/physics_types.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <okn/math/algebra/quat.hpp>

namespace okn::physics {

struct RigidBodyDesc {
    BodyType type = BodyType::kDynamic;
    Vec3 position{};
    okn::math::Quat rotation{};
    f32 mass = 1.0f;
    PhysicsMaterial material{};
};

} // namespace okn::physics