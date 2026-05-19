#pragma once

#include <okn/physics/broadphase/broadphase.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <vector>
#include <algorithm>

namespace okn::physics {

class BroadphaseSAP final : public IBroadphase {
public:
    void add_body(u32 body_id, const okn::math::Aabb& aabb) override;
    void remove_body(u32 body_id) override;
    void update_body(u32 body_id, const okn::math::Aabb& aabb) override;
    [[nodiscard]] auto find_pairs() -> std::vector<std::pair<u32, u32>> override;
    void clear() override;

private:
    struct Endpoint {
        u32 body_id;
        f32 value;
        bool is_min;
    };

    std::vector<Endpoint> x_axis_;
    std::vector<Endpoint> y_axis_;
    std::vector<Endpoint> z_axis_;

    void sort_and_sweep(const std::vector<Endpoint>& axis_a,
                        const std::vector<Endpoint>& axis_b,
                        const std::vector<Endpoint>& axis_c,
                        std::vector<std::pair<u32, u32>>& out_pairs);
};

} // namespace okn::physics
