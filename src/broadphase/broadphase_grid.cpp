#include <okn/physics/broadphase/broadphase_grid.hpp>
#include <unordered_set>
#include <cmath>

namespace okn::physics {

BroadphaseGrid::BroadphaseGrid(f32 cell_size)
    : cell_size_(cell_size > 0.0f ? cell_size : 1.0f)
    , inv_cell_size_(1.0f / cell_size_) {
}

auto BroadphaseGrid::hash_cell(i32 x, i32 y, i32 z) -> u64 {
    auto ux = static_cast<u64>(static_cast<u32>(x + 0x7FFFFFFF));
    auto uy = static_cast<u64>(static_cast<u32>(y + 0x7FFFFFFF));
    auto uz = static_cast<u64>(static_cast<u32>(z + 0x7FFFFFFF));
    return (ux << 42) ^ (uy << 21) ^ uz;
}

auto BroadphaseGrid::cell_for_point(f32 px, f32 py, f32 pz) const -> CellIndex {
    return {
        static_cast<i32>(std::floor(px * inv_cell_size_)),
        static_cast<i32>(std::floor(py * inv_cell_size_)),
        static_cast<i32>(std::floor(pz * inv_cell_size_)),
    };
}

auto BroadphaseGrid::compute_cells(const okn::math::Aabb& aabb) const -> std::vector<u64> {
    auto min_cell = cell_for_point(aabb.min.x, aabb.min.y, aabb.min.z);
    auto max_cell = cell_for_point(aabb.max.x, aabb.max.y, aabb.max.z);

    std::vector<u64> cells;
    for (i32 x = min_cell.x; x <= max_cell.x; ++x) {
        for (i32 y = min_cell.y; y <= max_cell.y; ++y) {
            for (i32 z = min_cell.z; z <= max_cell.z; ++z) {
                cells.push_back(hash_cell(x, y, z));
            }
        }
    }
    return cells;
}

void BroadphaseGrid::add_body(u32 body_id, const okn::math::Aabb& aabb) {
    remove_body(body_id);

    body_aabbs_[body_id] = aabb;
    auto cells = compute_cells(aabb);
    body_cells_[body_id] = cells;

    for (auto cell_hash : cells) {
        grid_[cell_hash].push_back(body_id);
    }
}

void BroadphaseGrid::remove_body(u32 body_id) {
    auto cell_it = body_cells_.find(body_id);
    if (cell_it != body_cells_.end()) {
        for (auto cell_hash : cell_it->second) {
            auto grid_it = grid_.find(cell_hash);
            if (grid_it != grid_.end()) {
                grid_it->second.erase(
                    std::remove(grid_it->second.begin(), grid_it->second.end(), body_id),
                    grid_it->second.end());
                if (grid_it->second.empty()) {
                    grid_.erase(grid_it);
                }
            }
        }
        body_cells_.erase(cell_it);
    }
    body_aabbs_.erase(body_id);
}

void BroadphaseGrid::update_body(u32 body_id, const okn::math::Aabb& aabb) {
    auto aabb_it = body_aabbs_.find(body_id);
    if (aabb_it != body_aabbs_.end()) {
        auto old_cells = compute_cells(aabb_it->second);
        auto new_cells = compute_cells(aabb);

        bool cells_changed = (old_cells.size() != new_cells.size());
        if (!cells_changed) {
            for (usize i = 0; i < old_cells.size(); ++i) {
                if (old_cells[i] != new_cells[i]) {
                    cells_changed = true;
                    break;
                }
            }
        }

        if (cells_changed) {
            remove_body(body_id);
            add_body(body_id, aabb);
        } else {
            body_aabbs_[body_id] = aabb;
        }
    } else {
        add_body(body_id, aabb);
    }
}

auto BroadphaseGrid::find_pairs() -> std::vector<std::pair<u32, u32>> {
    std::vector<std::pair<u32, u32>> pairs;
    std::unordered_set<u64> seen;

    for (const auto& [cell_hash, bodies] : grid_) {
        for (usize i = 0; i < bodies.size(); ++i) {
            auto bi = bodies[i];
            for (usize j = i + 1; j < bodies.size(); ++j) {
                auto bj = bodies[j];
                auto a = bi < bj ? bi : bj;
                auto b_val = bi < bj ? bj : bi;
                auto pair_key = (static_cast<u64>(a) << 32) | static_cast<u64>(b_val);
                if (seen.insert(pair_key).second) {
                    auto it_a = body_aabbs_.find(a);
                    auto it_b = body_aabbs_.find(b_val);
                    if (it_a != body_aabbs_.end() && it_b != body_aabbs_.end()) {
                        if (it_a->second.intersects(it_b->second)) {
                            pairs.emplace_back(a, b_val);
                        }
                    }
                }
            }
        }
    }
    return pairs;
}

void BroadphaseGrid::clear() {
    grid_.clear();
    body_cells_.clear();
    body_aabbs_.clear();
}

} // namespace okn::physics
