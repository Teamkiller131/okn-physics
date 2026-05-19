#pragma once

#include <okn/core/api/types.hpp>
#include <okn/math/geometry/aabb.hpp>
#include <vector>
#include <utility>

namespace okn::physics {

class IBroadphase {
public:
    virtual ~IBroadphase() = default;

    virtual void add_body(okn::core::u32 id, const okn::math::Aabb& aabb) = 0;
    virtual void remove_body(okn::core::u32 id) = 0;
    virtual void update_body(okn::core::u32 id, const okn::math::Aabb& aabb) = 0;
    [[nodiscard]] virtual auto find_pairs() -> std::vector<std::pair<okn::core::u32, okn::core::u32>> = 0;
    virtual void clear() = 0;
};

using u32 = okn::core::u32;
using u64 = okn::core::u64;
using i32 = okn::core::i32;
using f32 = okn::core::f32;
using usize = okn::core::usize;

} // namespace okn::physics
