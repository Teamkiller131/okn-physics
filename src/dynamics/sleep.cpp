#include <okn/physics/dynamics/sleep.hpp>
#include <cmath>

namespace okn::physics {

void SleepManager::update(RigidBody& body, f32 dt) {
    if (body.type == BodyType::kStatic) return;

    f32 vel_sq = body.linear_velocity.length_sq() + body.angular_velocity.length_sq();
    f32 threshold_sq = kSleepThreshold * kSleepThreshold;

    if (vel_sq < threshold_sq) {
        body.sleep_timer += dt;
        if (body.sleep_timer >= kSleepTime) {
            body.asleep = true;
            body.linear_velocity = Vec3::zero();
            body.angular_velocity = Vec3::zero();
        }
    } else {
        body.sleep_timer = 0.0f;
        body.asleep = false;
    }
}

void SleepManager::wake(RigidBody& body) {
    body.asleep = false;
    body.sleep_timer = 0.0f;
}

} // namespace okn::physics
