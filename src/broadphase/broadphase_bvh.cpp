#include <okn/physics/broadphase/broadphase_bvh.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <algorithm>
#include <functional>
#include <cfloat>


namespace okn::physics {

void BroadphaseBVH::add_body(u32 body_id, const okn::math::Aabb& aabb) {
    remove_leaf(body_id);
    insert_leaf(body_id, aabb);
}

void BroadphaseBVH::remove_body(u32 body_id) {
    remove_leaf(body_id);
}

void BroadphaseBVH::update_body(u32 body_id, const okn::math::Aabb& aabb) {
    auto it = body_to_leaf_.find(body_id);
    if (it != body_to_leaf_.end()) {
        nodes_[it->second].aabb = aabb;
        refit_bvh();
    } else {
        add_body(body_id, aabb);
    }
}

void BroadphaseBVH::insert_leaf(u32 body_id, const okn::math::Aabb& aabb) {
    Node leaf;
    leaf.aabb = aabb;
    leaf.body_id = body_id;
    leaf.left = -1;
    leaf.right = -1;

    auto leaf_idx = static_cast<i32>(nodes_.size());
    nodes_.push_back(leaf);

    if (nodes_.size() == 1) {
        body_to_leaf_[body_id] = 0;
        return;
    }

    auto sibling_idx = find_best_sibling(aabb);

    Node new_internal;
    new_internal.left = sibling_idx;
    new_internal.right = leaf_idx;
    new_internal.aabb = leaf.aabb.merged(nodes_[sibling_idx].aabb);
    new_internal.body_id = 0;

    nodes_.push_back(new_internal);
    auto new_internal_idx = static_cast<i32>(nodes_.size()) - 1;

    for (auto& [bid, node_idx] : body_to_leaf_) {
        if (node_idx == static_cast<u32>(sibling_idx)) {
            node_idx = new_internal_idx;
            break;
        }
    }

    body_to_leaf_[body_id] = static_cast<u32>(new_internal_idx);

    refit_bvh();
}

void BroadphaseBVH::remove_leaf(u32 body_id) {
    auto it = body_to_leaf_.find(body_id);
    if (it == body_to_leaf_.end()) {
        return;
    }

    auto leaf_idx = it->second;
    body_to_leaf_.erase(it);

    for (auto& [bid, node_idx] : body_to_leaf_) {
        if (node_idx == leaf_idx) {
            node_idx = static_cast<u32>(static_cast<i32>(leaf_idx) - 1);
        }
    }

    nodes_.erase(nodes_.begin() + leaf_idx);

    rebuild();
}

auto BroadphaseBVH::find_best_sibling(const okn::math::Aabb& leaf_aabb) const -> i32 {
    if (nodes_.empty()) {
        return -1;
    }

    f32 best_cost = FLT_MAX;
    i32 best_idx = 0;

    for (usize i = 0; i < nodes_.size(); ++i) {
        if (nodes_[i].is_leaf()) {
            auto merged = leaf_aabb.merged(nodes_[i].aabb);
            auto area = merged.extents().x * merged.extents().y * merged.extents().z;
            if (area < best_cost) {
                best_cost = area;
                best_idx = static_cast<i32>(i);
            }
        }
    }

    return best_idx;
}

void BroadphaseBVH::refit_bvh() {
    for (auto& node : nodes_) {
        if (node.is_leaf()) {
            continue;
        }
        if (node.left >= 0 && node.right >= 0) {
            node.aabb = nodes_[node.left].aabb.merged(nodes_[node.right].aabb);
        }
    }
}

void BroadphaseBVH::traverse_for_pairs(i32 node_idx, std::vector<std::pair<u32, u32>>& out_pairs) const {
    if (node_idx < 0 || (static_cast<usize>(node_idx) >= nodes_.size())) {
        return;
    }

    const auto& node = nodes_[node_idx];
    if (node.is_leaf()) {
        return;
    }

    std::function<void(i32, std::vector<u32>&)> collect_leaves;
    collect_leaves = [this, &collect_leaves](i32 idx, std::vector<u32>& leaves) {
        if (idx < 0 || (static_cast<usize>(idx) >= nodes_.size())) {
            return;
        }
        const auto& n = nodes_[idx];
        if (n.is_leaf()) {
            leaves.push_back(n.body_id);
            return;
        }
        collect_leaves(n.left, leaves);
        collect_leaves(n.right, leaves);
    };

    std::vector<u32> left_leaves;
    std::vector<u32> right_leaves;
    collect_leaves(node.left, left_leaves);
    collect_leaves(node.right, right_leaves);

    for (auto la : left_leaves) {
        for (auto rb : right_leaves) {
            if (nodes_[node.left].aabb.intersects(nodes_[node.right].aabb)) {
                auto a = la < rb ? la : rb;
                auto b = la < rb ? rb : la;
                out_pairs.emplace_back(a, b);
            }
        }
    }

    traverse_for_pairs(node.left, out_pairs);
    traverse_for_pairs(node.right, out_pairs);
}

auto BroadphaseBVH::find_pairs() -> std::vector<std::pair<u32, u32>> {
    std::vector<std::pair<u32, u32>> pairs;
    if (!nodes_.empty()) {
        auto root_idx = static_cast<i32>(nodes_.size()) - 1;
        traverse_for_pairs(root_idx, pairs);
    }
    return pairs;
}

void BroadphaseBVH::rebuild() {
    if (nodes_.empty()) {
        return;
    }

    std::vector<u32> body_ids;
    std::vector<okn::math::Aabb> aabbs;
    for (usize i = 0; i < nodes_.size(); ++i) {
        if (nodes_[i].is_leaf()) {
            body_ids.push_back(nodes_[i].body_id);
            aabbs.push_back(nodes_[i].aabb);
        }
    }

    nodes_.clear();
    body_to_leaf_.clear();

    if (body_ids.empty()) {
        return;
    }

    for (usize i = 0; i < body_ids.size(); ++i) {
        Node leaf;
        leaf.aabb = aabbs[i];
        leaf.body_id = body_ids[i];
        leaf.left = -1;
        leaf.right = -1;
        nodes_.push_back(leaf);
        body_to_leaf_[body_ids[i]] = static_cast<u32>(i);
    }
}

i32 BroadphaseBVH::build_recursive(std::vector<u32>& body_ids, usize start, usize end) {
    if (start >= end) {
        return -1;
    }

    if (end - start == 1) {
        auto it = body_to_leaf_.find(body_ids[start]);
        if (it != body_to_leaf_.end()) {
            return static_cast<i32>(it->second);
        }
        return -1;
    }

    okn::math::Aabb centroid_aabb;
    for (usize i = start; i < end; ++i) {
        auto it = body_to_leaf_.find(body_ids[i]);
        if (it != body_to_leaf_.end()) {
            auto center = nodes_[it->second].aabb.center();
            centroid_aabb.merge(center);
        }
    }

    auto ext = centroid_aabb.extents();
    i32 split_axis = 0;
    if (ext.y > ext.x) {
        split_axis = 1;
    }
    if (ext.z > ext.x && ext.z > ext.y) {
        split_axis = 2;
    }

    auto mid = (start + end) / 2;

    std::nth_element(body_ids.begin() + start, body_ids.begin() + mid, body_ids.begin() + end,
                     [this, split_axis](u32 a, u32 b) {
                         auto it_a = body_to_leaf_.find(a);
                         auto it_b = body_to_leaf_.find(b);
                         if (it_a == body_to_leaf_.end() || it_b == body_to_leaf_.end()) {
                             return false;
                         }
                         f32 ca = 0.0f;
                         f32 cb = 0.0f;
                         switch (split_axis) {
                         case 0:
                             ca = nodes_[it_a->second].aabb.center().x;
                             cb = nodes_[it_b->second].aabb.center().x;
                             break;
                         case 1:
                             ca = nodes_[it_a->second].aabb.center().y;
                             cb = nodes_[it_b->second].aabb.center().y;
                             break;
                         case 2:
                             ca = nodes_[it_a->second].aabb.center().z;
                             cb = nodes_[it_b->second].aabb.center().z;
                             break;
                         }
                         return ca < cb;
                     });

    auto left = build_recursive(body_ids, start, mid);
    auto right = build_recursive(body_ids, mid, end);

    if (left < 0 && right < 0) {
        return -1;
    }
    if (left < 0) {
        return right;
    }
    if (right < 0) {
        return left;
    }

    Node internal;
    internal.left = left;
    internal.right = right;
    internal.aabb = nodes_[left].aabb.merged(nodes_[right].aabb);
    internal.body_id = 0;
    nodes_.push_back(internal);

    return static_cast<i32>(nodes_.size()) - 1;
}

void BroadphaseBVH::clear() {
    nodes_.clear();
    body_to_leaf_.clear();
}

} // namespace okn::physics
