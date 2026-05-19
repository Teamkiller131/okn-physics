#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/physics/fluids/fluid_settings.hpp>

#include <vector>

namespace okn::physics {

struct FluidParticle {
    Vec3 position{0.0f, 0.0f, 0.0f};
    Vec3 velocity{0.0f, 0.0f, 0.0f};
    Vec3 force{0.0f, 0.0f, 0.0f};
    f32 density = 1000.0f;
    f32 pressure = 0.0f;
};

class FluidSystem {
public:
    explicit FluidSystem(const FluidSettings& settings);
    ~FluidSystem();

    auto step(f32 dt) -> void;
    auto add_particle(const Vec3& pos) -> u32;
    auto remove_particle(u32 index) -> void;
    auto reset() -> void;

    [[nodiscard]] auto particle_count() const -> std::size_t { return particles_.size(); }
    [[nodiscard]] auto settings() const -> const FluidSettings& { return settings_; }
    auto set_settings(const FluidSettings& s) -> void;

    [[nodiscard]] auto particle(u32 index) -> FluidParticle& { return particles_[index]; }
    [[nodiscard]] auto particle(u32 index) const -> const FluidParticle& { return particles_[index]; }

private:
    FluidSettings settings_;
    std::vector<FluidParticle> particles_;

    auto compute_density_pressure() -> void;
    auto compute_forces() -> void;
    auto integrate(f32 dt) -> void;
    auto kernel_poly6(f32 r, f32 h) const -> f32;
    auto kernel_spiky_grad(const Vec3& r_vec, f32 r, f32 h) const -> Vec3;
    auto kernel_viscosity_lap(f32 r, f32 h) const -> f32;
};

} // namespace okn::physics
