#pragma once

#include <okn/core/api/types.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <okn/math/geometry/aabb.hpp>

namespace okn::physics {

using okn::core::u32;
using okn::core::u64;
using okn::core::usize;
using okn::core::f32;
using okn::core::usize;
using okn::math::Vec3;
using okn::math::Aabb;

struct PhysicsMaterial {
    f32 friction = 0.5f;
    f32 restitution = 0.0f;
    f32 density = 1.0f;
};

enum class BodyType : u32 { kStatic = 0, kDynamic = 1, kKinematic = 2 };

enum class ShapeType : u32 {
    kSphere = 0, kBox = 1, kCapsule = 2, kCylinder = 3, kCone = 4,
    kHull = 5, kMesh = 6, kHeightfield = 7, kNotSet = 0xFF, kCount = 8
};

class ICollisionShape {
public:
    virtual ~ICollisionShape() = default;
    [[nodiscard]] virtual auto type_id() const -> u32 = 0;
    [[nodiscard]] virtual auto volume() const -> f32 = 0;
    [[nodiscard]] virtual auto inertia_tensor(f32 mass) const -> Vec3 = 0;
    [[nodiscard]] virtual auto support_point(const Vec3& direction) const -> Vec3 = 0;
    [[nodiscard]] virtual auto aabb() const -> Aabb = 0;
};

enum class JointType : u32 { kBall = 0, kHinge = 1, kSlider = 2, kDistance = 3, kFixed = 4 };

} // namespace okn::physics
