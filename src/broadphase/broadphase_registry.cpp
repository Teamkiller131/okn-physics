#include <okn/physics/broadphase/broadphase_registry.hpp>
#include <stdexcept>

namespace okn::physics {

void BroadphaseRegistry::register_broadphase(std::unique_ptr<IBroadphase> bp) {
    broadphases_.push_back(std::move(bp));
}

void BroadphaseRegistry::select(u32 index) {
    if (index >= broadphases_.size()) {
        return;
    }
    selected_index_ = index;
}

auto BroadphaseRegistry::active() -> IBroadphase* {
    if (selected_index_ >= broadphases_.size()) {
        return nullptr;
    }
    return broadphases_[selected_index_].get();
}

void BroadphaseRegistry::add_body(u32 bid, const okn::math::Aabb& aabb) {
    auto* bp = active();
    if (bp) {
        bp->add_body(bid, aabb);
    }
}

void BroadphaseRegistry::update_body(u32 bid, const okn::math::Aabb& aabb) {
    auto* bp = active();
    if (bp) {
        bp->update_body(bid, aabb);
    }
}

void BroadphaseRegistry::remove_body(u32 bid) {
    auto* bp = active();
    if (bp) {
        bp->remove_body(bid);
    }
}

auto BroadphaseRegistry::find_pairs() -> std::vector<std::pair<u32, u32>> {
    auto* bp = active();
    if (bp) {
        return bp->find_pairs();
    }
    return {};
}

void BroadphaseRegistry::clear() {
    auto* bp = active();
    if (bp) {
        bp->clear();
    }
}

} // namespace okn::physics
