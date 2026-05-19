#pragma once

#include <okn/physics/broadphase/broadphase.hpp>
#include <okn/math/geometry/aabb.hpp>
#include <vector>
#include <unordered_map>
#include <utility>
#include <algorithm>

namespace okn::physics {

class BroadphaseGrid final : public IBroadphase {
public:
    explicit BroadphaseGrid(f32 cell_size = 5.0f);

    void add_body(u32 body_id, const okn::math::Aabb& aabb) override;
    void remove_body(u32 body_id) override;
    void update_body(u32 body_id, const okn::math::Aabb& aabb) override;
    [[nodiscard]] auto find_pairs() -> std::vector<std::pair<u32, u32>> override;
    void clear() override;

private:
    f32 cell_size_;
    f32 inv_cell_size_;

    struct CellIndex {
        i32 x;
        i32 y;
        i32 z;
    };

    std::unordered_map<u64, std::vector<u32>> grid_;
    std::unordered_map<u32, std::vector<u64>> body_cells_;
    std::unordered_map<u32, okn::math::Aabb> body_aabbs_;

    [[nodiscard]] static auto hash_cell(i32 x, i32 y, i32 z) -> u64;

    [[nodiscard]] auto compute_cells(const okn::math::Aabb& aabb) const -> std::vector<u64>;
    auto cell_for_point(f32 px, f32 py, f32 pz) const -> CellIndex;
};

} // namespace okn::physics
