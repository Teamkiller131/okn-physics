#pragma once

#include <okn/physics/physics_types.hpp>

namespace okn::physics {

enum class FluidKernel : u32 { kPoly6 = 0, kSpiky = 1, kViscosity = 2 };

struct FluidSettings {
    f32 particle_radius = 0.05f;
    f32 smoothing_radius = 0.2f;
    f32 rest_density = 1000.0f;
    f32 gas_constant = 2000.0f;
    f32 viscosity = 0.01f;
    f32 mass = 0.02f;
    f32 gravity = 9.81f;
    f32 surface_tension = 0.0728f;
    f32 time_step = 1.0f / 120.0f;
    u32 max_particles = 4096;
    FluidKernel kernel = FluidKernel::kPoly6;
    bool enable_surface_tension = false;
};

} // namespace okn::physics
