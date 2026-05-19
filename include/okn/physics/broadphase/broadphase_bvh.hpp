#pragma once

#include <okn/physics/broadphase/broadphase.hpp>
#include <okn/math/geometry/aabb.hpp>
#include <vector>
#include <unordered_map>
#include <utility>

namespace okn::physics {

class BroadphaseBVH final : public IBroadphase {
public:
    void add_body(u32 body_id, const okn::math::Aabb& aabb) override;
    void remove_body(u32 body_id) override;
    void update_body(u32 body_id, const okn::math::Aabb& aabb) override;
    [[nodiscard]] auto find_pairs() -> std::vector<std::pair<u32, u32>> override;
    void clear() override;
    void rebuild();

private:
    struct Node {
        okn::math::Aabb aabb;
        i32 left = -1;
        i32 right = -1;
        u32 body_id = 0;

        [[nodiscard]] auto is_leaf() const -> bool { return left == -1; }
    };

    std::vector<Node> nodes_;
    std::unordered_map<u32, u32> body_to_leaf_;

    void insert_leaf(u32 body_id, const okn::math::Aabb& aabb);
    void remove_leaf(u32 body_id);
    void refit_bvh();
    i32 build_recursive(std::vector<u32>& body_ids, usize start, usize end);

    [[nodiscard]] auto find_best_sibling(const okn::math::Aabb& leaf_aabb) const -> i32;
    void traverse_for_pairs(i32 node_idx, std::vector<std::pair<u32, u32>>& out_pairs) const;
};

} // namespace okn::physics
