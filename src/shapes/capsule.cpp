#include <okn/physics/shapes/capsule.hpp>
#include <cmath>

namespace okn::physics {

static constexpr f32 kPi = 3.14159265358979323846f;

Capsule::Capsule(f32 radius, f32 half_height)
    : radius_(radius), half_height_(half_height) {}

auto Capsule::type_id() const -> u32 {
    return static_cast<u32>(ShapeType::kCapsule);
}

auto Capsule::volume() const -> f32 {
    return kPi * radius_ * radius_ * (4.0f * radius_ / 3.0f + 2.0f * half_height_);
}

auto Capsule::inertia_tensor(f32 mass) const -> Vec3 {
    f32 r = radius_;
    f32 h = half_height_;

    f32 v_cyl = kPi * r * r * 2.0f * h;
    f32 v_caps = (4.0f / 3.0f) * kPi * r * r * r;
    f32 v_total = v_cyl + v_caps;

    if (v_total < 1e-12f) {
        return Vec3::zero();
    }

    f32 m_cyl = mass * v_cyl / v_total;
    f32 m_caps = mass * v_caps / v_total;

    f32 i_yy = m_cyl * r * r * 0.5f + m_caps * r * r * 0.4f;

    f32 i_xx_cyl = m_cyl * (3.0f * r * r + 4.0f * h * h) / 12.0f;

    f32 hemi_cm = m_caps * r * r * 0.2f;
    f32 hemi_mass = m_caps * 0.5f;
    f32 hemi_dist = h + 3.0f * r / 8.0f;
    f32 i_xx_caps = hemi_cm * 2.0f + 2.0f * hemi_mass * hemi_dist * hemi_dist;

    f32 i_xx = i_xx_cyl + i_xx_caps;

    return {i_xx, i_yy, i_xx};
}

auto Capsule::support_point(const Vec3& direction) const -> Vec3 {
    f32 len_sq = direction.length_sq();
    Vec3 core = Vec3{0.0f, (direction.y >= 0.0f ? half_height_ : -half_height_), 0.0f};
    if (len_sq < 1e-12f) {
        return core;
    }
    Vec3 sphere_support = direction.normalized() * radius_;
    return core + sphere_support;
}

auto Capsule::aabb() const -> Aabb {
    f32 ext = radius_ + half_height_;
    return Aabb(
        Vec3{-radius_, -ext, -radius_},
        Vec3{radius_, ext, radius_}
    );
}

} // namespace okn::physics
