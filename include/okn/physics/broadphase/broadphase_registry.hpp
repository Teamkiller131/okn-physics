#pragma once

#include <okn/physics/broadphase/broadphase.hpp>
#include <memory>
#include <vector>

namespace okn::physics {

class BroadphaseRegistry final {
public:
    void register_broadphase(std::unique_ptr<IBroadphase> bp);
    void select(u32 index);

    void add_body(u32 bid, const okn::math::Aabb& aabb);
    void update_body(u32 bid, const okn::math::Aabb& aabb);
    void remove_body(u32 bid);
    [[nodiscard]] auto find_pairs() -> std::vector<std::pair<u32, u32>>;
    void clear();

    enum class Algorithm : u32 {
        kSAP = 0,
        kBVH = 1,
        kGrid = 2,
    };

private:
    std::vector<std::unique_ptr<IBroadphase>> broadphases_;
    u32 selected_index_ = 0;

    [[nodiscard]] auto active() -> IBroadphase*;
};

} // namespace okn::physics
