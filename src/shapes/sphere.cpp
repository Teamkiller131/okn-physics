#include <okn/physics/shapes/sphere.hpp>
#include <cmath>

namespace okn::physics {

static constexpr f32 kPi = 3.14159265358979323846f;

Sphere::Sphere(f32 radius) : radius_(radius) {}

auto Sphere::type_id() const -> u32 {
    return static_cast<u32>(ShapeType::kSphere);
}

auto Sphere::volume() const -> f32 {
    return (4.0f / 3.0f) * kPi * radius_ * radius_ * radius_;
}

auto Sphere::inertia_tensor(f32 mass) const -> Vec3 {
    f32 i = (2.0f / 5.0f) * mass * radius_ * radius_;
    return {i, i, i};
}

auto Sphere::support_point(const Vec3& direction) const -> Vec3 {
    f32 len_sq = direction.length_sq();
    if (len_sq < 1e-12f) {
        return Vec3::zero();
    }
    return direction.normalized() * radius_;
}

auto Sphere::aabb() const -> Aabb {
    return Aabb(
        Vec3{-radius_, -radius_, -radius_},
        Vec3{radius_, radius_, radius_}
    );
}

} // namespace okn::physics
