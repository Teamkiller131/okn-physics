#pragma once

#include <okn/math/common/types.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <okn/math/algebra/quat.hpp>
#include <functional>
#include <vector>

namespace okn::physics {

class GjkDetector {
public:
    struct ShapeData {
        std::function<okn::math::Vec3(const okn::math::Vec3&)> support;
    };

    struct Result {
        bool intersecting;
        okn::math::Vec3 closest_a;
        okn::math::Vec3 closest_b;
        okn::math::f32 distance;
        std::vector<okn::math::Vec3> simplex;
    };

    [[nodiscard]] auto intersect(const ShapeData& shape_a, const okn::math::Vec3& pos_a, const okn::math::Quat& rot_a,
                                  const ShapeData& shape_b, const okn::math::Vec3& pos_b, const okn::math::Quat& rot_b) -> Result;

private:
    struct SimplexVertex {
        okn::math::Vec3 point;
        okn::math::Vec3 support_a;
        okn::math::Vec3 support_b;
    };

    struct Simplex {
        SimplexVertex vertices[4];
        okn::math::u32 count;
    };

    [[nodiscard]] static auto make_world_support(const ShapeData& shape, const okn::math::Vec3& pos, const okn::math::Quat& rot)
        -> std::function<okn::math::Vec3(const okn::math::Vec3&)>;

    [[nodiscard]] static auto support_minkowski(const std::function<okn::math::Vec3(const okn::math::Vec3&)>& supp_a,
                                                 const std::function<okn::math::Vec3(const okn::math::Vec3&)>& supp_b,
                                                 const okn::math::Vec3& dir) -> SimplexVertex;

    auto update_simplex(Simplex& simplex, okn::math::Vec3& search_dir) -> bool;
    auto compute_closest_points(const Simplex& simplex) -> std::pair<okn::math::Vec3, okn::math::Vec3>;
};

} // namespace okn::physics
