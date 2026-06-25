#include <okn/physics/dynamics/body.hpp>

namespace okn::physics {

RigidBody::RigidBody() = default;

void RigidBody::apply_force(const Vec3& force, const Vec3& point) {
    force_accumulator += force;
    torque_accumulator += Vec3::cross(point - position, force);
}

void RigidBody::apply_impulse(const Vec3& impulse, const Vec3& point) {
    linear_velocity += impulse * inv_mass;
    Vec3 r = point - position;
    Vec3 angular_impulse = Vec3::cross(r, impulse);
    angular_velocity.x += inv_inertia_tensor.x * angular_impulse.x;
    angular_velocity.y += inv_inertia_tensor.y * angular_impulse.y;
    angular_velocity.z += inv_inertia_tensor.z * angular_impulse.z;
}

void RigidBody::set_shape(ICollisionShape* shape) {
    shape_ = shape;
}

} // namespace okn::physics
