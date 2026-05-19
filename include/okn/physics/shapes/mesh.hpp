#pragma once

#include <okn/physics/shapes/shape.hpp>
#include <vector>

namespace okn::physics {

class Mesh : public ICollisionShape {
public:
    Mesh();
    explicit Mesh(std::vector<Vec3> vertices, std::vector<u32> triangle_indices);
    ~Mesh() override = default;

    [[nodiscard]] auto type_id() const -> u32 override;
    [[nodiscard]] auto volume() const -> f32 override;
    [[nodiscard]] auto inertia_tensor(f32 mass) const -> Vec3 override;
    [[nodiscard]] auto support_point(const Vec3& direction) const -> Vec3 override;
    [[nodiscard]] auto aabb() const -> Aabb override;

    [[nodiscard]] auto vertices() const -> const std::vector<Vec3>& { return vertices_; }
    [[nodiscard]] auto triangle_indices() const -> const std::vector<u32>& { return triangle_indices_; }

private:
    std::vector<Vec3> vertices_;
    std::vector<u32> triangle_indices_;
};

} // namespace okn::physics
