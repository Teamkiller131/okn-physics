#pragma once

#include <okn/physics/physics_types.hpp>

namespace okn::physics {

enum class CcdMode : u32 { kNone = 0, kSweep = 1, kConservativeAdvancement = 2 };

struct CcdConfig {
    CcdMode mode = CcdMode::kNone;
    f32 toi_epsilon = 1e-5f;
    f32 linear_tolerance = 1e-4f;
    f32 angular_tolerance = 0.01f;
    u32 max_iterations = 32;
    bool enable_body_pairs = true;
};

} // namespace okn::physics
