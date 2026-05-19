#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/math/algebra/quat.hpp>
#include <okn/physics/detection/gjk.hpp>
#include <okn/physics/detection/epa.hpp>
#include <okn/physics/detection/contact_manifold.hpp>
#include <functional>

namespace okn::physics {

class RigidBody;

struct CollisionShapeData {
    ShapeType type;
    Vec3 position;
    okn::math::Quat rotation;
    void* shape_specific_data;
};

class CollisionDispatch {
public:
    CollisionDispatch();

    [[nodiscard]] auto detect(const CollisionShapeData& a, const CollisionShapeData& b) -> ContactManifold;
    [[nodiscard]] auto compute_contacts(RigidBody* a, RigidBody* b) -> ContactManifold;

private:
    GjkDetector gjk_;
    EpaDetector epa_;

    using SupportFn = std::function<Vec3(const Vec3&)>;
    using DispatchFn = auto (CollisionDispatch::*)(const CollisionShapeData& a, const CollisionShapeData& b) -> ContactManifold;

    DispatchFn dispatch_table_[static_cast<u32>(ShapeType::kCount)][static_cast<u32>(ShapeType::kCount)];

    [[nodiscard]] auto make_support(ShapeType type, const void* data, const Vec3& pos, const okn::math::Quat& rot) -> SupportFn;
    [[nodiscard]] auto make_body_support(RigidBody* body) -> SupportFn;
    auto gjk_epa_dispatch(const CollisionShapeData& a, const CollisionShapeData& b) -> ContactManifold;
};

} // namespace okn::physics
