#include <okn/physics/solver/solver_pgs.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <algorithm>
#include <cmath>

namespace okn::physics {

PgsSolver::PgsSolver(const Config& config) : config_(config) {}

void PgsSolver::solve(const std::vector<RigidBody*>& island,
                      std::vector<ContactManifold>& contacts, f32 dt) {
    std::vector<ContactManifold*> island_contacts;
    for (auto& manifold : contacts) {
        for (auto* body : island) {
            if (body->body_id == manifold.body_a || body->body_id == manifold.body_b) {
                island_contacts.push_back(&manifold);
                break;
            }
        }
    }

    // ── Phase 1: Bounce (one-shot, not iterative) ──────────
    // Apply restitution ONCE per contact using pre-solve velocity.
    // This prevents multiple contacts from absorbing each other's bounce.
    for (auto* manifold : island_contacts) {
        RigidBody* body_a = nullptr;
        RigidBody* body_b = nullptr;
        for (auto* body : island) {
            if (body->body_id == manifold->body_a) body_a = body;
            if (body->body_id == manifold->body_b) body_b = body;
        }
        if (!body_a || !body_b) continue;
        for (auto& cp : manifold->points) {
            apply_bounce(cp, *body_a, *body_b, dt);
        }
    }

    // ── Phase 2: PGS iterations (bias + friction only) ──────
    for (u32 iteration = 0; iteration < config_.iterations; ++iteration) {
        for (auto* manifold : island_contacts) {
            RigidBody* body_a = nullptr;
            RigidBody* body_b = nullptr;
            for (auto* body : island) {
                if (body->body_id == manifold->body_a) body_a = body;
                if (body->body_id == manifold->body_b) body_b = body;
            }
            if (!body_a || !body_b) continue;
            for (auto& cp : manifold->points) {
                solve_contact(cp, *body_a, *body_b, dt);
            }
        }
    }
}

void PgsSolver::apply_bounce(ContactPoint& cp, RigidBody& a, RigidBody& b, f32 dt) {
    (void)dt;
    if (a.type == BodyType::kStatic && b.type == BodyType::kStatic) return;

    f32 restitution = a.material.restitution * b.material.restitution;
    if (restitution < 0.001f) return;

    Vec3 r_a = {cp.position.x - a.position.x, cp.position.y - a.position.y, cp.position.z - a.position.z};
    Vec3 r_b = {cp.position.x - b.position.x, cp.position.y - b.position.y, cp.position.z - b.position.z};
    Vec3 vel_a = a.linear_velocity + Vec3::cross(a.angular_velocity, r_a);
    Vec3 vel_b = b.linear_velocity + Vec3::cross(b.angular_velocity, r_b);
    f32 vn = Vec3::dot({vel_b.x-vel_a.x, vel_b.y-vel_a.y, vel_b.z-vel_a.z}, cp.normal);

    // Only bounce on significant impact
    if (vn >= -1.0f) return;

    Vec3 normal = cp.normal;
    f32 inv_a = (a.type == BodyType::kStatic) ? 0.0f : a.inv_mass;
    f32 inv_b = (b.type == BodyType::kStatic) ? 0.0f : b.inv_mass;
    f32 inv_sum = inv_a + inv_b;
    if (inv_sum <= 0.0f) return;

    Vec3 cross_a = Vec3::cross(r_a, normal);
    Vec3 cross_b = Vec3::cross(r_b, normal);
    f32 ta = (a.type == BodyType::kStatic) ? 0.0f : (a.inv_inertia_tensor.x*cross_a.x*cross_a.x + a.inv_inertia_tensor.y*cross_a.y*cross_a.y + a.inv_inertia_tensor.z*cross_a.z*cross_a.z);
    f32 tb = (b.type == BodyType::kStatic) ? 0.0f : (b.inv_inertia_tensor.x*cross_b.x*cross_b.x + b.inv_inertia_tensor.y*cross_b.y*cross_b.y + b.inv_inertia_tensor.z*cross_b.z*cross_b.z);
    f32 denom = inv_sum + ta + tb;
    if (denom <= 0.0f) return;

    // One-shot bounce impulse: reverse velocity with restitution
    f32 j = -(1.0f + restitution) * vn / denom;

    Vec3 impulse = {normal.x * j, normal.y * j, normal.z * j};
    if (a.type != BodyType::kStatic) {
        a.linear_velocity.x -= impulse.x * a.inv_mass;
        a.linear_velocity.y -= impulse.y * a.inv_mass;
        a.linear_velocity.z -= impulse.z * a.inv_mass;
        Vec3 aa = Vec3::cross(r_a, impulse);
        a.angular_velocity.x -= a.inv_inertia_tensor.x * aa.x;
        a.angular_velocity.y -= a.inv_inertia_tensor.y * aa.y;
        a.angular_velocity.z -= a.inv_inertia_tensor.z * aa.z;
    }
    if (b.type != BodyType::kStatic) {
        b.linear_velocity.x += impulse.x * b.inv_mass;
        b.linear_velocity.y += impulse.y * b.inv_mass;
        b.linear_velocity.z += impulse.z * b.inv_mass;
        Vec3 ab = Vec3::cross(r_b, impulse);
        b.angular_velocity.x += b.inv_inertia_tensor.x * ab.x;
        b.angular_velocity.y += b.inv_inertia_tensor.y * ab.y;
        b.angular_velocity.z += b.inv_inertia_tensor.z * ab.z;
    }
}

void PgsSolver::solve_contact(ContactPoint& cp, RigidBody& a, RigidBody& b, f32 dt) {
    if (a.type == BodyType::kStatic && b.type == BodyType::kStatic) return;

    Vec3 r_a = {cp.position.x - a.position.x, cp.position.y - a.position.y, cp.position.z - a.position.z};
    Vec3 r_b = {cp.position.x - b.position.x, cp.position.y - b.position.y, cp.position.z - b.position.z};

    Vec3 vel_a = a.linear_velocity + Vec3::cross(a.angular_velocity, r_a);
    Vec3 vel_b = b.linear_velocity + Vec3::cross(b.angular_velocity, r_b);
    Vec3 relative_vel = {vel_b.x - vel_a.x, vel_b.y - vel_a.y, vel_b.z - vel_a.z};

    f32 vn = Vec3::dot(relative_vel, cp.normal);
    Vec3 normal = cp.normal;

    f32 inv_a = (a.type == BodyType::kStatic) ? 0.0f : a.inv_mass;
    f32 inv_b = (b.type == BodyType::kStatic) ? 0.0f : b.inv_mass;
    f32 inv_mass_sum = inv_a + inv_b;
    if (inv_mass_sum <= 0.0f) return;

    Vec3 cross_a = Vec3::cross(r_a, normal);
    Vec3 cross_b = Vec3::cross(r_b, normal);
    f32 term_a = (a.type == BodyType::kStatic) ? 0.0f :
        (a.inv_inertia_tensor.x * cross_a.x * cross_a.x +
         a.inv_inertia_tensor.y * cross_a.y * cross_a.y +
         a.inv_inertia_tensor.z * cross_a.z * cross_a.z);
    f32 term_b = (b.type == BodyType::kStatic) ? 0.0f :
        (b.inv_inertia_tensor.x * cross_b.x * cross_b.x +
         b.inv_inertia_tensor.y * cross_b.y * cross_b.y +
         b.inv_inertia_tensor.z * cross_b.z * cross_b.z);
    f32 denom = inv_mass_sum + term_a + term_b;
    if (denom <= 0.0f) return;

    // Bias for penetration correction (velocity-level, no bounce)
    f32 excess = cp.penetration - config_.slop;
    f32 bias = 0.0f;
    if (excess > 0.0f) {
        bias = config_.baumgarte * excess / dt;
        if (bias > 6.0f) bias = 6.0f;
    }

    // Never skip if approaching or penetrating
    if (vn >= 0.0f && excess <= 0.0f) return;

    f32 target_vn = bias; // only correct penetration, no restitution here
    f32 needed_dv = target_vn - vn;
    if (needed_dv <= 0.0f) return;

    f32 j = needed_dv / denom;

    f32 old_j = cp.accumulated_normal_impulse;
    cp.accumulated_normal_impulse = std::max(0.0f, old_j + j);
    j = cp.accumulated_normal_impulse - old_j;

    if (j <= 0.0f) return;

    Vec3 impulse = {normal.x * j, normal.y * j, normal.z * j};

    if (a.type != BodyType::kStatic) {
        a.linear_velocity.x -= impulse.x * a.inv_mass;
        a.linear_velocity.y -= impulse.y * a.inv_mass;
        a.linear_velocity.z -= impulse.z * a.inv_mass;
        Vec3 ang_a = Vec3::cross(r_a, impulse);
        a.angular_velocity.x -= a.inv_inertia_tensor.x * ang_a.x;
        a.angular_velocity.y -= a.inv_inertia_tensor.y * ang_a.y;
        a.angular_velocity.z -= a.inv_inertia_tensor.z * ang_a.z;
    }
    if (b.type != BodyType::kStatic) {
        b.linear_velocity.x += impulse.x * b.inv_mass;
        b.linear_velocity.y += impulse.y * b.inv_mass;
        b.linear_velocity.z += impulse.z * b.inv_mass;
        Vec3 ang_b = Vec3::cross(r_b, impulse);
        b.angular_velocity.x += b.inv_inertia_tensor.x * ang_b.x;
        b.angular_velocity.y += b.inv_inertia_tensor.y * ang_b.y;
        b.angular_velocity.z += b.inv_inertia_tensor.z * ang_b.z;
    }

    // ── Friction ───────────────────────────────────────────
    vel_a = a.linear_velocity + Vec3::cross(a.angular_velocity, r_a);
    vel_b = b.linear_velocity + Vec3::cross(b.angular_velocity, r_b);
    relative_vel = {vel_b.x - vel_a.x, vel_b.y - vel_a.y, vel_b.z - vel_a.z};

    f32 vt_n = Vec3::dot(relative_vel, normal);
    Vec3 tangent_vel = {relative_vel.x - vt_n * normal.x,
                        relative_vel.y - vt_n * normal.y,
                        relative_vel.z - vt_n * normal.z};
    f32 vt_len = std::sqrt(tangent_vel.x*tangent_vel.x + tangent_vel.y*tangent_vel.y + tangent_vel.z*tangent_vel.z);
    if (vt_len > 0.0001f) {
        Vec3 tangent_dir = {tangent_vel.x/vt_len, tangent_vel.y/vt_len, tangent_vel.z/vt_len};
        Vec3 cross_ta = Vec3::cross(r_a, tangent_dir);
        Vec3 cross_tb = Vec3::cross(r_b, tangent_dir);
        f32 tta = (a.type == BodyType::kStatic) ? 0.0f : (a.inv_inertia_tensor.x*cross_ta.x*cross_ta.x + a.inv_inertia_tensor.y*cross_ta.y*cross_ta.y + a.inv_inertia_tensor.z*cross_ta.z*cross_ta.z);
        f32 ttb = (b.type == BodyType::kStatic) ? 0.0f : (b.inv_inertia_tensor.x*cross_tb.x*cross_tb.x + b.inv_inertia_tensor.y*cross_tb.y*cross_tb.y + b.inv_inertia_tensor.z*cross_tb.z*cross_tb.z);
        f32 denom_t = inv_mass_sum + tta + ttb;
        if (denom_t > 0.0f) {
            f32 jt = -vt_len / denom_t;
            // Coulomb limit: |friction| <= mu * accumulated_normal
            f32 mu = a.material.friction * b.material.friction;
            f32 jt_max = mu * cp.accumulated_normal_impulse;
            // Also limit per-step friction to prevent spin→linear launch
            if (jt_max > 0.5f) jt_max = 0.5f;
            if (jt > jt_max) jt = jt_max;
            if (jt < -jt_max) jt = -jt_max;
            Vec3 fi = {tangent_dir.x*jt, tangent_dir.y*jt, tangent_dir.z*jt};
            if (a.type != BodyType::kStatic) {
                a.linear_velocity.x -= fi.x * a.inv_mass;
                a.linear_velocity.y -= fi.y * a.inv_mass;
                a.linear_velocity.z -= fi.z * a.inv_mass;
                Vec3 fa = Vec3::cross(r_a, fi);
                a.angular_velocity.x -= a.inv_inertia_tensor.x * fa.x;
                a.angular_velocity.y -= a.inv_inertia_tensor.y * fa.y;
                a.angular_velocity.z -= a.inv_inertia_tensor.z * fa.z;
            }
            if (b.type != BodyType::kStatic) {
                b.linear_velocity.x += fi.x * b.inv_mass;
                b.linear_velocity.y += fi.y * b.inv_mass;
                b.linear_velocity.z += fi.z * b.inv_mass;
                Vec3 fb = Vec3::cross(r_b, fi);
                b.angular_velocity.x += b.inv_inertia_tensor.x * fb.x;
                b.angular_velocity.y += b.inv_inertia_tensor.y * fb.y;
                b.angular_velocity.z += b.inv_inertia_tensor.z * fb.z;
            }
        }
    }
}

} // namespace okn::physics
