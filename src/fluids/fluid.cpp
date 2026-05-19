#include <okn/physics/fluids/fluid.hpp>

#include <cmath>
#include <numbers>

namespace okn::physics {

FluidSystem::FluidSystem(const FluidSettings& settings)
    : settings_(settings)
{
}

FluidSystem::~FluidSystem() = default;

auto FluidSystem::set_settings(const FluidSettings& s) -> void
{
    settings_ = s;
}

auto FluidSystem::reset() -> void
{
    particles_.clear();
}

auto FluidSystem::add_particle(const Vec3& pos) -> u32
{
    if (particles_.size() >= settings_.max_particles) {
        return 0;
    }
    FluidParticle p;
    p.position = pos;
    p.velocity = Vec3{0.0f, 0.0f, 0.0f};
    p.force = Vec3{0.0f, 0.0f, 0.0f};
    p.density = settings_.rest_density;
    p.pressure = 0.0f;
    particles_.push_back(p);
    return static_cast<u32>(particles_.size() - 1);
}

auto FluidSystem::remove_particle(u32 index) -> void
{
    if (index < particles_.size()) {
        particles_[index] = particles_.back();
        particles_.pop_back();
    }
}

auto FluidSystem::step(f32 dt) -> void
{
    settings_.time_step = dt;
    compute_density_pressure();
    compute_forces();
    integrate(dt);
}

auto FluidSystem::compute_density_pressure() -> void
{
    const f32 h = settings_.smoothing_radius;
    const f32 rest_rho = settings_.rest_density;
    const f32 k = settings_.gas_constant;
    const f32 mass = settings_.mass;
    const usize n = particles_.size();

    for (usize i = 0; i < n; ++i) {
        f32 density = 0.0f;
        for (usize j = 0; j < n; ++j) {
            const f32 dx = particles_[j].position.x - particles_[i].position.x;
            const f32 dy = particles_[j].position.y - particles_[i].position.y;
            const f32 dz = particles_[j].position.z - particles_[i].position.z;
            const f32 r_sq = dx * dx + dy * dy + dz * dz;
            const f32 r = std::sqrt(r_sq);
            density += mass * kernel_poly6(r, h);
        }
        particles_[i].density = density;
        particles_[i].pressure = k * (density - rest_rho);
    }
}

auto FluidSystem::compute_forces() -> void
{
    const f32 h = settings_.smoothing_radius;
    const f32 mass = settings_.mass;
    const f32 mu = settings_.viscosity;
    const f32 g = settings_.gravity;
    const usize n = particles_.size();

    for (usize i = 0; i < n; ++i) {
        Vec3 f_pressure{0.0f, 0.0f, 0.0f};
        Vec3 f_viscosity{0.0f, 0.0f, 0.0f};

        const f32 p_i = particles_[i].pressure;

        for (usize j = 0; j < n; ++j) {
            if (i == j) {
                continue;
            }

            const f32 dx = particles_[j].position.x - particles_[i].position.x;
            const f32 dy = particles_[j].position.y - particles_[i].position.y;
            const f32 dz = particles_[j].position.z - particles_[i].position.z;
            const f32 r_sq = dx * dx + dy * dy + dz * dz;
            const f32 r = std::sqrt(r_sq);

            if (r > h || r < 1e-10f) {
                continue;
            }

            const Vec3 r_vec{dx, dy, dz};
            const f32 rho_j = particles_[j].density;
            const f32 p_j = particles_[j].pressure;

            const f32 p_avg = (p_i + p_j) / (2.0f * rho_j);
            const Vec3 grad = kernel_spiky_grad(r_vec, r, h);
            f_pressure.x -= mass * p_avg * grad.x;
            f_pressure.y -= mass * p_avg * grad.y;
            f_pressure.z -= mass * p_avg * grad.z;

            const f32 lap = kernel_viscosity_lap(r, h);
            const f32 vel_diff_x = particles_[j].velocity.x - particles_[i].velocity.x;
            const f32 vel_diff_y = particles_[j].velocity.y - particles_[i].velocity.y;
            const f32 vel_diff_z = particles_[j].velocity.z - particles_[i].velocity.z;
            f_viscosity.x += mu * mass * vel_diff_x * lap / rho_j;
            f_viscosity.y += mu * mass * vel_diff_y * lap / rho_j;
            f_viscosity.z += mu * mass * vel_diff_z * lap / rho_j;
        }

        particles_[i].force.x = f_pressure.x + f_viscosity.x;
        particles_[i].force.y = f_pressure.y + f_viscosity.y - g;
        particles_[i].force.z = f_pressure.z + f_viscosity.z;
    }
}

auto FluidSystem::integrate(f32 dt) -> void
{
    for (auto& p : particles_) {
        p.velocity.x += p.force.x * dt;
        p.velocity.y += p.force.y * dt;
        p.velocity.z += p.force.z * dt;
        p.position.x += p.velocity.x * dt;
        p.position.y += p.velocity.y * dt;
        p.position.z += p.velocity.z * dt;
    }
}

auto FluidSystem::kernel_poly6(f32 r, f32 h) const -> f32
{
    if (r >= h) {
        return 0.0f;
    }
    constexpr f32 factor = 315.0f / (64.0f * std::numbers::pi_v<f32>);
    const f32 h_sq = h * h;
    const f32 diff = h_sq - r * r;
    return factor * diff * diff * diff / (h_sq * h_sq * h_sq * h * h * h);
}

auto FluidSystem::kernel_spiky_grad(const Vec3& r_vec, f32 r, f32 h) const -> Vec3
{
    if (r >= h || r < 1e-12f) {
        return Vec3{0.0f, 0.0f, 0.0f};
    }
    constexpr f32 factor = -45.0f / (std::numbers::pi_v<f32>);
    const f32 diff = h - r;
    const f32 coeff = factor * diff * diff / (h * h * h * h * h * h * r);
    return Vec3{r_vec.x * coeff, r_vec.y * coeff, r_vec.z * coeff};
}

auto FluidSystem::kernel_viscosity_lap(f32 r, f32 h) const -> f32
{
    if (r >= h) {
        return 0.0f;
    }
    constexpr f32 factor = 45.0f / (std::numbers::pi_v<f32>);
    return factor * (h - r) / (h * h * h * h * h * h);
}

} // namespace okn::physics
