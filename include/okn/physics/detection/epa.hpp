#pragma once

#include <okn/math/common/types.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <okn/math/algebra/quat.hpp>
#include <okn/physics/detection/gjk.hpp>
#include <okn/physics/detection/contact_manifold.hpp>
#include <vector>

namespace okn::physics {

class EpaDetector {
public:
    [[nodiscard]] auto compute_penetration(const std::vector<okn::math::Vec3>& gjk_simplex,
                                            const GjkDetector::ShapeData& shape_a,
                                            const GjkDetector::ShapeData& shape_b) -> ContactManifold;
};

} // namespace okn::physics
