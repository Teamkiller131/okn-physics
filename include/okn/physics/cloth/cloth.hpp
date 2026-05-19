#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/physics/cloth/cloth_settings.hpp>

#include <vector>

namespace okn::physics {

struct ClothParticle {
    Vec3 position{0.0f, 0.0f, 0.0f};
    Vec3 previous{0.0f, 0.0f, 0.0f};
    Vec3 velocity{0.0f, 0.0f, 0.0f};
    Vec3 force{0.0f, 0.0f, 0.0f};
    f32 mass = 1.0f;
    f32 inverse_mass = 1.0f;
    bool fixed = false;
};

class Cloth {
public:
    explicit Cloth(const ClothSettings& settings);
    ~Cloth();

    auto step(f32 dt) -> void;
    auto reset() -> void;

    [[nodiscard]] auto particle_count() const -> std::size_t { return particles_.size(); }
    [[nodiscard]] auto settings() const -> const ClothSettings& { return settings_; }
    auto set_settings(const ClothSettings& s) -> void;
    auto apply_wind(const Vec3& direction, f32 strength) -> void;

    [[nodiscard]] auto particle(u32 row, u32 col) -> ClothParticle&;
    [[nodiscard]] auto particle(u32 row, u32 col) const -> const ClothParticle&;

private:
    ClothSettings settings_;
    std::vector<ClothParticle> particles_;
    std::vector<std::pair<u32, u32>> structural_springs_;
    std::vector<std::pair<u32, u32>> bend_springs_;
    std::vector<std::pair<u32, u32>> shear_springs_;

    auto build_grid() -> void;
    auto add_springs() -> void;
    auto accumulate_forces() -> void;
    auto integrate(f32 dt) -> void;
    auto satisfy_constraints() -> void;
    [[nodiscard]] auto particle_index(u32 row, u32 col) const -> u32;
};

} // namespace okn::physics
