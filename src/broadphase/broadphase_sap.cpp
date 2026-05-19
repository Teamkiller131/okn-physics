#include <okn/physics/broadphase/broadphase_sap.hpp>
#include <unordered_set>
#include <utility>

namespace okn::physics {

void BroadphaseSAP::add_body(u32 body_id, const okn::math::Aabb& aabb) {
    x_axis_.push_back({body_id, aabb.min.x, true});
    x_axis_.push_back({body_id, aabb.max.x, false});
    y_axis_.push_back({body_id, aabb.min.y, true});
    y_axis_.push_back({body_id, aabb.max.y, false});
    z_axis_.push_back({body_id, aabb.min.z, true});
    z_axis_.push_back({body_id, aabb.max.z, false});
}

void BroadphaseSAP::remove_body(u32 body_id) {
    auto remove_from = [body_id](std::vector<Endpoint>& axis) {
        axis.erase(std::remove_if(axis.begin(), axis.end(),
                                  [body_id](const Endpoint& ep) { return ep.body_id == body_id; }),
                   axis.end());
    };
    remove_from(x_axis_);
    remove_from(y_axis_);
    remove_from(z_axis_);
}

void BroadphaseSAP::update_body(u32 body_id, const okn::math::Aabb& aabb) {
    remove_body(body_id);
    add_body(body_id, aabb);
}

void BroadphaseSAP::sort_and_sweep(const std::vector<Endpoint>& axis_a,
                                   const std::vector<Endpoint>& axis_b,
                                   const std::vector<Endpoint>& axis_c,
                                   std::vector<std::pair<u32, u32>>& out_pairs) {
    auto sorted_by_value = [](const Endpoint& a, const Endpoint& b) {
        if (a.value != b.value) {
            return a.value < b.value;
        }
        return a.is_min && !b.is_min;
    };

    auto x_sorted = axis_a;
    auto y_sorted = axis_b;
    auto z_sorted = axis_c;

    std::sort(x_sorted.begin(), x_sorted.end(), sorted_by_value);
    std::sort(y_sorted.begin(), y_sorted.end(), sorted_by_value);
    std::sort(z_sorted.begin(), z_sorted.end(), sorted_by_value);

    std::unordered_set<u32> active_x;
    std::unordered_set<u32> overlapping_x;

    for (const auto& ep : x_sorted) {
        (void)ep;
        if (ep.is_min) {
            for (u32 other : active_x) {
                auto key = (static_cast<u64>(ep.body_id) << 32) | static_cast<u64>(other);
                overlapping_x.insert(static_cast<u32>(key));
            }
            active_x.insert(ep.body_id);
        } else {
            active_x.erase(ep.body_id);
        }
    }

    std::unordered_set<u32> overlapping_xy;
    std::unordered_set<u32> active_y;

    for (const auto& ep : y_sorted) {
        if (ep.is_min) {
            for (u32 other : active_y) {
                auto pair_key = (static_cast<u64>(ep.body_id) << 32) | static_cast<u64>(other);
                if (overlapping_x.contains(static_cast<u32>(pair_key))) {
                    overlapping_xy.insert(static_cast<u32>(pair_key));
                }
            }
            active_y.insert(ep.body_id);
        } else {
            active_y.erase(ep.body_id);
        }
    }

    std::unordered_set<u32> active_z;

    for (const auto& ep : z_sorted) {
        if (ep.is_min) {
            for (u32 other : active_z) {
                auto pair_key = (static_cast<u64>(ep.body_id) << 32) | static_cast<u64>(other);
                if (overlapping_xy.contains(static_cast<u32>(pair_key))) {
                    auto a = ep.body_id < other ? ep.body_id : other;
                    auto b = ep.body_id < other ? other : ep.body_id;
                    out_pairs.emplace_back(a, b);
                }
            }
            active_z.insert(ep.body_id);
        } else {
            active_z.erase(ep.body_id);
        }
    }
}

auto BroadphaseSAP::find_pairs() -> std::vector<std::pair<u32, u32>> {
    std::vector<std::pair<u32, u32>> pairs;
    sort_and_sweep(x_axis_, y_axis_, z_axis_, pairs);
    return pairs;
}

void BroadphaseSAP::clear() {
    x_axis_.clear();
    y_axis_.clear();
    z_axis_.clear();
}

} // namespace okn::physics
