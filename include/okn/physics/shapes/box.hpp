#pragma once

#include <okn/physics/shapes/shape.hpp>

namespace okn::physics {

class Box : public ICollisionShape {
public:
    explicit Box(const Vec3& half_extents = Vec3{1.0f, 1.0f, 1.0f});
    ~Box() override = default;

    [[nodiscard]] auto type_id() const -> u32 override;
    [[nodiscard]] auto volume() const -> f32 override;
    [[nodiscard]] auto inertia_tensor(f32 mass) const -> Vec3 override;
    [[nodiscard]] auto support_point(const Vec3& direction) const -> Vec3 override;
    [[nodiscard]] auto aabb() const -> Aabb override;

    [[nodiscard]] auto half_extents() const -> const Vec3& { return half_extents_; }
    auto set_half_extents(const Vec3& h) -> void { half_extents_ = h; }

private:
    Vec3 half_extents_;
};

} // namespace okn::physics
