#pragma once

#include <okn/physics/shapes/shape.hpp>
#include <vector>

namespace okn::physics {

class Heightfield : public ICollisionShape {
public:
    Heightfield();
    explicit Heightfield(u32 rows, u32 cols, std::vector<f32> heights, const Vec3& scale = Vec3{1.0f, 1.0f, 1.0f});
    ~Heightfield() override = default;

    [[nodiscard]] auto type_id() const -> u32 override;
    [[nodiscard]] auto volume() const -> f32 override;
    [[nodiscard]] auto inertia_tensor(f32 mass) const -> Vec3 override;
    [[nodiscard]] auto support_point(const Vec3& direction) const -> Vec3 override;
    [[nodiscard]] auto aabb() const -> Aabb override;

    [[nodiscard]] auto rows() const -> u32 { return rows_; }
    [[nodiscard]] auto cols() const -> u32 { return cols_; }
    [[nodiscard]] auto heights() const -> const std::vector<f32>& { return heights_; }
    [[nodiscard]] auto scale() const -> const Vec3& { return scale_; }
    auto set_scale(const Vec3& s) -> void { scale_ = s; }

private:
    u32 rows_;
    u32 cols_;
    std::vector<f32> heights_;
    Vec3 scale_;

    [[nodiscard]] auto height_at(u32 row, u32 col) const -> f32;
    [[nodiscard]] auto world_pos(u32 row, u32 col) const -> Vec3;
};

} // namespace okn::physics
