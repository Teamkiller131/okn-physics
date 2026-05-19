#include <okn/physics/shapes/cylinder.hpp>
#include <cmath>

namespace okn::physics {

static constexpr f32 kPi = 3.14159265358979323846f;

Cylinder::Cylinder(f32 radius, f32 half_height)
    : radius_(radius), half_height_(half_height) {}

auto Cylinder::type_id() const -> u32 {
    return static_cast<u32>(ShapeType::kCylinder);
}

auto Cylinder::volume() const -> f32 {
    return 2.0f * kPi * radius_ * radius_ * half_height_;
}

auto Cylinder::inertia_tensor(f32 mass) const -> Vec3 {
    f32 r = radius_;
    f32 h = half_height_;
    f32 i_xx = mass * (3.0f * r * r + 4.0f * h * h) / 12.0f;
    f32 i_yy = mass * r * r * 0.5f;
    return {i_xx, i_yy, i_xx};
}

auto Cylinder::support_point(const Vec3& direction) const -> Vec3 {
    f32 dx = direction.x;
    f32 dz = direction.z;
    f32 l_sq = dx * dx + dz * dz;

    f32 y = (direction.y >= 0.0f ? half_height_ : -half_height_);

    if (l_sq < 1e-12f) {
        return {radius_, 0.0f, y};
    }

    f32 inv_l = 1.0f / std::sqrt(l_sq);
    return {radius_ * dx * inv_l, y, radius_ * dz * inv_l};
}

auto Cylinder::aabb() const -> Aabb {
    return Aabb(
        Vec3{-radius_, -half_height_, -radius_},
        Vec3{radius_, half_height_, radius_}
    );
}

} // namespace okn::physics
