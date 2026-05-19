#pragma once

#include <okn/physics/shapes/shape.hpp>
#include <vector>

namespace okn::physics {

class Hull : public ICollisionShape {
public:
    Hull();
    explicit Hull(std::vector<Vec3> points);
    ~Hull() override = default;

    [[nodiscard]] auto type_id() const -> u32 override;
    [[nodiscard]] auto volume() const -> f32 override;
    [[nodiscard]] auto inertia_tensor(f32 mass) const -> Vec3 override;
    [[nodiscard]] auto support_point(const Vec3& direction) const -> Vec3 override;
    [[nodiscard]] auto aabb() const -> Aabb override;

    [[nodiscard]] auto points() const -> const std::vector<Vec3>& { return points_; }
    auto set_points(std::vector<Vec3> pts) -> void;

    static auto from_cloud(const std::vector<Vec3>& point_cloud) -> Hull;

private:
    std::vector<Vec3> points_;
};

} // namespace okn::physics
