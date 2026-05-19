#pragma once

#include <okn/physics/physics_types.hpp>
#include <vector>
#include <span>

namespace okn::physics {

struct ContactPoint {
    Vec3 position{};
    Vec3 normal{};
    f32 penetration = 0.0f;
    f32 accumulated_normal_impulse = 0.0f;
    f32 accumulated_tangent_impulse = 0.0f;
};

struct ContactManifold {
    static constexpr u32 kMaxContacts = 4;

    u32 body_a = 0;
    u32 body_b = 0;
    std::vector<ContactPoint> points;

    auto add_contact(const ContactPoint& cp) -> void;
    [[nodiscard]] auto point_count() const -> usize { return points.size(); }
    auto clear() -> void { points.clear(); }
};

} // namespace okn::physics
