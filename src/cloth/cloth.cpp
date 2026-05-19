#include <okn/physics/cloth/cloth.hpp>

#include <cmath>

namespace okn::physics {

namespace {
    inline f32 damp_scale(f32 val, f32 damp_amount) {
        return val / (1.0f + damp_amount);
    }
}

Cloth::Cloth(const ClothSettings& settings)
    : settings_(settings)
{
    build_grid();
    add_springs();
}

Cloth::~Cloth() = default;

auto Cloth::set_settings(const ClothSettings& s) -> void
{
    settings_ = s;
    build_grid();
    add_springs();
}

auto Cloth::reset() -> void
{
    const ClothSettings s = settings_;
    settings_ = s;
    build_grid();
    add_springs();
}

auto Cloth::step(f32 dt) -> void
{
    settings_.time_step = dt;
    accumulate_forces();
    integrate(dt);
    satisfy_constraints();
}

auto Cloth::apply_wind(const Vec3& direction, f32 strength) -> void
{
    settings_.wind_direction = direction;
    settings_.wind_strength = strength;
}

auto Cloth::particle(u32 row, u32 col) -> ClothParticle&
{
    return particles_[particle_index(row, col)];
}

auto Cloth::particle(u32 row, u32 col) const -> const ClothParticle&
{
    return particles_[particle_index(row, col)];
}

auto Cloth::build_grid() -> void
{
    const u32 w = settings_.grid_width;
    const u32 h = settings_.grid_height;
    const f32 spacing = settings_.grid_spacing;
    const f32 particle_mass = settings_.mass / static_cast<f32>(w * h);

    particles_.clear();
    particles_.reserve(w * h);

    for (u32 y = 0; y < h; ++y) {
        for (u32 x = 0; x < w; ++x) {
            ClothParticle p;
            const f32 px = (static_cast<f32>(x) - static_cast<f32>(w - 1) * 0.5f) * spacing;
            const f32 py = 0.0f;
            const f32 pz = (static_cast<f32>(y) - static_cast<f32>(h - 1) * 0.5f) * spacing;
            p.position = Vec3{px, py, pz};
            p.previous = p.position;
            p.velocity = Vec3{0.0f, 0.0f, 0.0f};
            p.force = Vec3{0.0f, 0.0f, 0.0f};
            p.mass = particle_mass;
            p.inverse_mass = 1.0f / particle_mass;
            p.fixed = settings_.fixed_top_row && (y == 0);
            if (p.fixed) {
                p.inverse_mass = 0.0f;
            }
            particles_.push_back(p);
        }
    }
}

auto Cloth::add_springs() -> void
{
    structural_springs_.clear();
    bend_springs_.clear();
    shear_springs_.clear();

    const u32 w = settings_.grid_width;
    const u32 h = settings_.grid_height;

    for (u32 y = 0; y < h; ++y) {
        for (u32 x = 0; x < w; ++x) {
            const u32 idx = particle_index(x, y);

            if (x + 1 < w) {
                structural_springs_.emplace_back(idx, particle_index(x + 1, y));
            }
            if (y + 1 < h) {
                structural_springs_.emplace_back(idx, particle_index(x, y + 1));
            }
            if (x + 2 < w) {
                bend_springs_.emplace_back(idx, particle_index(x + 2, y));
            }
            if (y + 2 < h) {
                bend_springs_.emplace_back(idx, particle_index(x, y + 2));
            }
            if (x + 1 < w && y + 1 < h) {
                shear_springs_.emplace_back(idx, particle_index(x + 1, y + 1));
            }
            if (x > 0 && y + 1 < h) {
                shear_springs_.emplace_back(idx, particle_index(x - 1, y + 1));
            }
        }
    }
}

auto Cloth::accumulate_forces() -> void
{
    const f32 g = settings_.gravity;
    const Vec3 wind_force{
        settings_.wind_direction.x * settings_.wind_strength,
        settings_.wind_direction.y * settings_.wind_strength,
        settings_.wind_direction.z * settings_.wind_strength
    };

    for (auto& p : particles_) {
        if (p.fixed) {
            p.force = Vec3{0.0f, 0.0f, 0.0f};
            continue;
        }
        p.force.x = wind_force.x;
        p.force.y = wind_force.y - g * p.mass;
        p.force.z = wind_force.z;
    }
}

auto Cloth::integrate(f32 dt) -> void
{
    const f32 damp = settings_.damping;
    const f32 dt_sq = dt * dt;

    if (settings_.solver == ClothSolver::kVerlet) {
        for (auto& p : particles_) {
            if (p.fixed) {
                continue;
            }
            const Vec3 acc{
                p.force.x * p.inverse_mass,
                p.force.y * p.inverse_mass,
                p.force.z * p.inverse_mass
            };
            const f32 damp_f = 1.0f / (1.0f + damp * dt);
            const Vec3 new_pos{
                (2.0f * p.position.x - p.previous.x + acc.x * dt_sq) * damp_f,
                (2.0f * p.position.y - p.previous.y + acc.y * dt_sq) * damp_f,
                (2.0f * p.position.z - p.previous.z + acc.z * dt_sq) * damp_f
            };
            p.previous = p.position;
            p.position = new_pos;
        }
    } else {
        for (auto& p : particles_) {
            if (p.fixed) {
                continue;
            }
            const Vec3 acc{
                p.force.x * p.inverse_mass,
                p.force.y * p.inverse_mass,
                p.force.z * p.inverse_mass
            };
            p.velocity.x += acc.x * dt;
            p.velocity.y += acc.y * dt;
            p.velocity.z += acc.z * dt;
            p.velocity.x = damp_scale(p.velocity.x, damp * dt);
            p.velocity.y = damp_scale(p.velocity.y, damp * dt);
            p.velocity.z = damp_scale(p.velocity.z, damp * dt);
            p.previous = p.position;
            p.position.x += p.velocity.x * dt;
            p.position.y += p.velocity.y * dt;
            p.position.z += p.velocity.z * dt;
        }
    }
}

auto Cloth::satisfy_constraints() -> void
{
    const f32 stiffness = settings_.stiffness;
    const f32 bend_stiff = settings_.bend_stiffness;
    const u32 iters = settings_.iterations;
    const f32 spacing = settings_.grid_spacing;

    for (u32 iter = 0; iter < iters; ++iter) {
        const f32 iter_factor = 1.0f - (static_cast<f32>(iter) / static_cast<f32>(iters));
        const f32 eff_stiff = stiffness * (0.5f + 0.5f * iter_factor);

        auto solve_springs = [&](const std::vector<std::pair<u32, u32>>& springs, f32 rest_len, f32 k) {
            for (const auto& [i, j] : springs) {
                ClothParticle& a = particles_[i];
                ClothParticle& b = particles_[j];

                const f32 dx = b.position.x - a.position.x;
                const f32 dy = b.position.y - a.position.y;
                const f32 dz = b.position.z - a.position.z;
                const f32 len = std::sqrt(dx * dx + dy * dy + dz * dz);

                if (len < 1e-10f) {
                    continue;
                }

                const f32 inv_len = 1.0f / len;
                const f32 diff = (len - rest_len) * k;
                const f32 total_inv_mass = a.inverse_mass + b.inverse_mass;

                if (total_inv_mass < 1e-12f) {
                    continue;
                }

                const f32 correction = diff / total_inv_mass;
                const f32 nx = dx * inv_len;
                const f32 ny = dy * inv_len;
                const f32 nz = dz * inv_len;

                if (a.inverse_mass > 0.0f) {
                    a.position.x += nx * correction * a.inverse_mass;
                    a.position.y += ny * correction * a.inverse_mass;
                    a.position.z += nz * correction * a.inverse_mass;
                }
                if (b.inverse_mass > 0.0f) {
                    b.position.x -= nx * correction * b.inverse_mass;
                    b.position.y -= ny * correction * b.inverse_mass;
                    b.position.z -= nz * correction * b.inverse_mass;
                }
            }
        };

        solve_springs(structural_springs_, spacing, eff_stiff);
        solve_springs(bend_springs_, spacing * 2.0f, bend_stiff);
        solve_springs(shear_springs_, spacing * 1.414f, eff_stiff * 0.5f);
    }
}

auto Cloth::particle_index(u32 row, u32 col) const -> u32
{
    return row * settings_.grid_width + col;
}

} // namespace okn::physics
