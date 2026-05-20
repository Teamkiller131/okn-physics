#include <okn/physics/dynamics/body.hpp>
#include <cmath>

namespace okn::physics {

namespace {

struct RotMat {
    f32 m00, m01, m02;
    f32 m10, m11, m12;
    f32 m20, m21, m22;
};

auto quat_to_rot_mat(f32 qx, f32 qy, f32 qz, f32 qw) -> RotMat {
    f32 xx = qx * qx, yy = qy * qy, zz = qz * qz;
    f32 xy = qx * qy, xz = qx * qz, yz = qy * qz;
    f32 wx = qw * qx, wy = qw * qy, wz = qw * qz;
    return {
        1.0f - 2.0f * (yy + zz), 2.0f * (xy - wz),       2.0f * (xz + wy),
        2.0f * (xy + wz),         1.0f - 2.0f * (xx + zz), 2.0f * (yz - wx),
        2.0f * (xz - wy),         2.0f * (yz + wx),         1.0f - 2.0f * (xx + yy)
    };
}

auto quat_mul(const okn::math::Quat& a, const okn::math::Quat& b) -> okn::math::Quat {
    return {
        a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
        a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
        a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
        a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z
    };
}

auto quat_normalize(okn::math::Quat q) -> okn::math::Quat {
    f32 len_sq = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w;
    if (len_sq > 1e-10f) {
        f32 inv = 1.0f / std::sqrt(len_sq);
        q.x *= inv;
        q.y *= inv;
        q.z *= inv;
        q.w *= inv;
    }
    return q;
}

} // namespace

RigidBody::RigidBody() = default;

void RigidBody::integrate(f32 dt) {
    if (type == BodyType::kStatic) return;
    if (asleep) return;

    linear_velocity += force_accumulator * (inv_mass * dt);

    Vec3 angular_acc{};
    angular_acc.x = inv_inertia_tensor.x * torque_accumulator.x;
    angular_acc.y = inv_inertia_tensor.y * torque_accumulator.y;
    angular_acc.z = inv_inertia_tensor.z * torque_accumulator.z;
    angular_velocity += angular_acc * dt;

    okn::math::Quat omega_quat(angular_velocity.x, angular_velocity.y, angular_velocity.z, 0.0f);
    okn::math::Quat dq = quat_mul(omega_quat, rotation);
    dq.x *= 0.5f * dt;
    dq.y *= 0.5f * dt;
    dq.z *= 0.5f * dt;
    dq.w *= 0.5f * dt;
    rotation.x += dq.x;
    rotation.y += dq.y;
    rotation.z += dq.z;
    rotation.w += dq.w;
    rotation = quat_normalize(rotation);

    position += linear_velocity * dt;
}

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

auto RigidBody::world_aabb() const -> okn::math::Aabb {
    if (shape_) {
        auto sa = shape_->aabb();
        // If no rotation, simple translation
        if (rotation.x == 0 && rotation.y == 0 && rotation.z == 0) {
            return {okn::math::Vec3{sa.min.x+position.x, sa.min.y+position.y, sa.min.z+position.z},
                    okn::math::Vec3{sa.max.x+position.x, sa.max.y+position.y, sa.max.z+position.z}};
        }
        // With rotation: transform 8 corners and take min/max
        RotMat rm = quat_to_rot_mat(rotation.x, rotation.y, rotation.z, rotation.w);
        f32 hx = (sa.max.x - sa.min.x) * 0.5f;
        f32 hy = (sa.max.y - sa.min.y) * 0.5f;
        f32 hz = (sa.max.z - sa.min.z) * 0.5f;
        f32 ex[8] = {-hx, hx, -hx, hx, -hx, hx, -hx, hx};
        f32 ey[8] = {-hy, -hy, hy, hy, -hy, -hy, hy, hy};
        f32 ez[8] = {-hz, -hz, -hz, -hz, hz, hz, hz, hz};
        okn::math::Vec3 world_min{1e30f, 1e30f, 1e30f};
        okn::math::Vec3 world_max{-1e30f, -1e30f, -1e30f};
        for (int i = 0; i < 8; i++) {
            f32 wx = rm.m00*ex[i] + rm.m01*ey[i] + rm.m02*ez[i] + position.x;
            f32 wy = rm.m10*ex[i] + rm.m11*ey[i] + rm.m12*ez[i] + position.y;
            f32 wz = rm.m20*ex[i] + rm.m21*ey[i] + rm.m22*ez[i] + position.z;
            if (wx < world_min.x) world_min.x = wx;
            if (wy < world_min.y) world_min.y = wy;
            if (wz < world_min.z) world_min.z = wz;
            if (wx > world_max.x) world_max.x = wx;
            if (wy > world_max.y) world_max.y = wy;
            if (wz > world_max.z) world_max.z = wz;
        }
        return {world_min, world_max};
    }
    okn::math::Vec3 half_extent(0.5f, 0.5f, 0.5f);
    return {position - half_extent, position + half_extent};
}

} // namespace okn::physics
