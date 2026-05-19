#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/physics/dynamics/body.hpp>

namespace okn::physics {

class SleepManager {
public:
    static constexpr f32 kSleepThreshold = 0.1f;
    static constexpr f32 kSleepTime = 1.0f;

    void update(RigidBody& body, f32 dt);
    void wake(RigidBody& body);
};

} // namespace okn::physics
