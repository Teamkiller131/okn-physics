#include <okn/physics/shapes/cone.hpp>
#include <cmath>

namespace okn::physics {

static constexpr f32 kPi = 3.14159265358979323846f;

Cone::Cone(f32 radius, f32 half_height)
    : radius_(radius), half_height_(half_height) {}

auto Cone::type_id() const -> u32 {
    return static_cast<u32>(ShapeType::kCone);
}

auto Cone::volume() const -> f32 {
    return (2.0f / 3.0f) * kPi * radius_ * radius_ * half_height_;
}

auto Cone::inertia_tensor(f32 mass) const -> Vec3 {
    f32 r = radius_;
    f32 h = half_height_;
    f32 i_xx = mass * (3.0f * r * r / 20.0f + 2.0f * h * h / 5.0f);
    f32 i_yy = mass * 3.0f * r * r / 10.0f;
    return {i_xx, i_yy, i_xx};
}

auto Cone::support_point(const Vec3& direction) const -> Vec3 {
    f32 dx = direction.x;
    f32 dy = direction.y;
    f32 dz = direction.z;
    f32 l = std::sqrt(dx * dx + dz * dz);

    if (dy * 2.0f * half_height_ > radius_ * l) {
        return {0.0f, half_height_, 0.0f};
    }

    if (l < 1e-12f) {
        return {0.0f, -half_height_, 0.0f};
    }

    f32 inv_l = 1.0f / l;
    return {radius_ * dx * inv_l, -half_height_, radius_ * dz * inv_l};
}

auto Cone::aabb() const -> Aabb {
    return Aabb(
        Vec3{-radius_, -half_height_, -radius_},
        Vec3{radius_, half_height_, radius_}
    );
}

} // namespace okn::physics
