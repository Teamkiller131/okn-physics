#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <okn/math/algebra/quat.hpp>
#include <okn/math/geometry/aabb.hpp>

namespace okn::physics {

struct RigidBodyDesc {
    okn::math::Vec3 position{};
    okn::math::Quat rotation{0.0f, 0.0f, 0.0f, 1.0f};
    okn::math::Vec3 linear_velocity{};
    okn::math::Vec3 angular_velocity{};

    f32 mass = 1.0f;
    f32 inv_mass = 1.0f;
    okn::math::Vec3 inertia_tensor{1.0f, 1.0f, 1.0f};
    okn::math::Vec3 inv_inertia_tensor{1.0f, 1.0f, 1.0f};

    BodyType type = BodyType::kDynamic;
    PhysicsMaterial material{};

    u32 collision_mask = 0xFFFFFFFF;
    u32 collision_group = 0;
};

} // namespace okn::physics
