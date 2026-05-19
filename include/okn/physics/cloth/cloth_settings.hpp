#pragma once

#include <okn/physics/physics_types.hpp>

namespace okn::physics {

enum class ClothSolver : u32 { kExplicitEuler = 0, kVerlet = 1, kImplicit = 2 };

struct ClothSettings {
    f32 gravity = 9.81f;
    f32 mass = 1.0f;
    f32 stiffness = 100.0f;
    f32 damping = 5.0f;
    f32 bend_stiffness = 10.0f;
    f32 wind_strength = 0.0f;
    Vec3 wind_direction{1.0f, 0.0f, 0.0f};
    f32 time_step = 1.0f / 60.0f;
    u32 iterations = 4;
    u32 grid_width = 16;
    u32 grid_height = 16;
    f32 grid_spacing = 0.1f;
    ClothSolver solver = ClothSolver::kVerlet;
    bool enable_self_collision = false;
    bool fixed_top_row = true;
};

} // namespace okn::physics
