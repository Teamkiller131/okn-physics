#include <okn/physics/shapes/box.hpp>
#include <cmath>

namespace okn::physics {

Box::Box(const Vec3& half_extents) : half_extents_(half_extents) {}

auto Box::type_id() const -> u32 {
    return static_cast<u32>(ShapeType::kBox);
}

auto Box::volume() const -> f32 {
    return 8.0f * half_extents_.x * half_extents_.y * half_extents_.z;
}

auto Box::inertia_tensor(f32 mass) const -> Vec3 {
    f32 hx = half_extents_.x;
    f32 hy = half_extents_.y;
    f32 hz = half_extents_.z;
    f32 m3 = mass / 3.0f;
    return {
        m3 * (hy * hy + hz * hz),
        m3 * (hx * hx + hz * hz),
        m3 * (hx * hx + hy * hy)
    };
}

auto Box::support_point(const Vec3& direction) const -> Vec3 {
    return {
        direction.x >= 0.0f ? half_extents_.x : -half_extents_.x,
        direction.y >= 0.0f ? half_extents_.y : -half_extents_.y,
        direction.z >= 0.0f ? half_extents_.z : -half_extents_.z
    };
}

auto Box::aabb() const -> Aabb {
    return Aabb(
        Vec3{-half_extents_.x, -half_extents_.y, -half_extents_.z},
        Vec3{half_extents_.x, half_extents_.y, half_extents_.z}
    );
}

} // namespace okn::physics
