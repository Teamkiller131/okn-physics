#include <okn/physics/dynamics/island_builder.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <unordered_map>
#include <algorithm>

namespace okn::physics {

auto IslandBuilder::build_islands(const std::vector<RigidBody*>& bodies,
                                  const std::vector<ContactManifold>& contacts)
    -> std::vector<std::vector<RigidBody*>> {

    std::unordered_map<u32, u32> body_to_index;
    for (usize i = 0; i < bodies.size(); ++i) {
        body_to_index[bodies[i]->body_id] = static_cast<u32>(i);
    }

    std::vector<u32> parent(bodies.size());
    for (u32 i = 0; i < parent.size(); ++i) {
        parent[i] = i;
    }

    auto find = [&](u32 x) -> u32 {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };

    auto unite = [&](u32 a, u32 b) {
        u32 ra = find(a);
        u32 rb = find(b);
        if (ra != rb) {
            parent[rb] = ra;
        }
    };

    for (const auto& contact : contacts) {
        auto it_a = body_to_index.find(contact.body_a);
        auto it_b = body_to_index.find(contact.body_b);
        if (it_a != body_to_index.end() && it_b != body_to_index.end()) {
            unite(it_a->second, it_b->second);
        }
    }

    std::unordered_map<u32, std::vector<RigidBody*>> island_map;
    for (u32 i = 0; i < parent.size(); ++i) {
        RigidBody* body = bodies[i];
        u32 root = find(i);
        island_map[root].push_back(body);
    }
    // Filter out islands that contain only static bodies
    std::vector<u32> remove_roots;
    for (auto& [root, island] : island_map) {
        bool has_dynamic = false;
        for (auto* b : island) {
            if (b->type != BodyType::kStatic) { has_dynamic = true; break; }
        }
        if (!has_dynamic) remove_roots.push_back(root);
    }
    for (auto root : remove_roots) {
        island_map.erase(root);
    }

    std::vector<std::vector<RigidBody*>> islands;
    islands.reserve(island_map.size());
    for (auto& [_, island] : island_map) {
        islands.push_back(std::move(island));
    }

    return islands;
}

} // namespace okn::physics
