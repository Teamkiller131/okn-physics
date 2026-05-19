#include <okn/physics/shapes/mesh.hpp>
#include <algorithm>
#include <limits>

namespace okn::physics {

Mesh::Mesh() : vertices_(), triangle_indices_() {}

Mesh::Mesh(std::vector<Vec3> vertices, std::vector<u32> triangle_indices)
    : vertices_(std::move(vertices)), triangle_indices_(std::move(triangle_indices)) {}

auto Mesh::type_id() const -> u32 {
    return static_cast<u32>(ShapeType::kMesh);
}

auto Mesh::volume() const -> f32 {
    return 0.0f;
}

auto Mesh::inertia_tensor(f32 mass) const -> Vec3 {
    (void)mass;
    return Vec3::zero();
}

auto Mesh::support_point(const Vec3& direction) const -> Vec3 {
    if (vertices_.empty()) {
        return Vec3::zero();
    }

    f32 best_dot = -std::numeric_limits<f32>::max();
    u32 best_idx = 0;

    for (u32 i = 0; i < static_cast<u32>(vertices_.size()); ++i) {
        f32 d = Vec3::dot(vertices_[i], direction);
        if (d > best_dot) {
            best_dot = d;
            best_idx = i;
        }
    }

    return vertices_[best_idx];
}

auto Mesh::aabb() const -> Aabb {
    if (vertices_.empty()) {
        return Aabb(Vec3::zero(), Vec3::zero());
    }

    Vec3 mn(std::numeric_limits<f32>::max(),
            std::numeric_limits<f32>::max(),
            std::numeric_limits<f32>::max());
    Vec3 mx(-std::numeric_limits<f32>::max(),
            -std::numeric_limits<f32>::max(),
            -std::numeric_limits<f32>::max());

    for (const auto& v : vertices_) {
        if (v.x < mn.x) mn.x = v.x;
        if (v.y < mn.y) mn.y = v.y;
        if (v.z < mn.z) mn.z = v.z;
        if (v.x > mx.x) mx.x = v.x;
        if (v.y > mx.y) mx.y = v.y;
        if (v.z > mx.z) mx.z = v.z;
    }

    return Aabb(mn, mx);
}

} // namespace okn::physics
