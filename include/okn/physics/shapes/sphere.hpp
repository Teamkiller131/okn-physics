#pragma once

#include <okn/physics/shapes/shape.hpp>

namespace okn::physics {

class Sphere : public ICollisionShape {
public:
    explicit Sphere(f32 radius = 1.0f);
    ~Sphere() override = default;

    [[nodiscard]] auto type_id() const -> u32 override;
    [[nodiscard]] auto volume() const -> f32 override;
    [[nodiscard]] auto inertia_tensor(f32 mass) const -> Vec3 override;
    [[nodiscard]] auto support_point(const Vec3& direction) const -> Vec3 override;
    [[nodiscard]] auto aabb() const -> Aabb override;

    [[nodiscard]] auto radius() const -> f32 { return radius_; }
    auto set_radius(f32 r) -> void { radius_ = r; }

private:
    f32 radius_;
};

} // namespace okn::physics
