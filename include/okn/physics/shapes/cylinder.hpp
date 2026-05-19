#pragma once

#include <okn/physics/shapes/shape.hpp>

namespace okn::physics {

class Cylinder : public ICollisionShape {
public:
    explicit Cylinder(f32 radius = 0.5f, f32 half_height = 1.0f);
    ~Cylinder() override = default;

    [[nodiscard]] auto type_id() const -> u32 override;
    [[nodiscard]] auto volume() const -> f32 override;
    [[nodiscard]] auto inertia_tensor(f32 mass) const -> Vec3 override;
    [[nodiscard]] auto support_point(const Vec3& direction) const -> Vec3 override;
    [[nodiscard]] auto aabb() const -> Aabb override;

    [[nodiscard]] auto radius() const -> f32 { return radius_; }
    [[nodiscard]] auto half_height() const -> f32 { return half_height_; }
    auto set_radius(f32 r) -> void { radius_ = r; }
    auto set_half_height(f32 h) -> void { half_height_ = h; }

private:
    f32 radius_;
    f32 half_height_;
};

} // namespace okn::physics
