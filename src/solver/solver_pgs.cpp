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

    for (auto* manifold : island_contacts) {
        RigidBody* body_a = nullptr;
        RigidBody* body_b = nullptr;
        for (auto* body : island) {
            if (body->body_id == manifold->body_a) body_a = body;
            if (body->body_id == manifold->body_b) body_b = body;
        }
        if (!body_a || !body_b) continue;

        for (auto& cp : manifold->points) {
            f32 penetration = cp.penetration - config_.slop;
            if (penetration <= 0.0f) continue;

            f32 inv_a2 = (body_a->type == BodyType::kStatic) ? 0.0f : body_a->inv_mass;
            f32 inv_b2 = (body_b->type == BodyType::kStatic) ? 0.0f : body_b->inv_mass;
            f32 total_inv_mass = inv_a2 + inv_b2;
            if (total_inv_mass <= 0.0f) continue;

            f32 correction = (config_.baumgarte / dt) * penetration / total_inv_mass;
            Vec3 correction_vec = cp.normal * correction;

            if (body_a->type != BodyType::kStatic) {
                body_a->position -= correction_vec * body_a->inv_mass;
            }
            if (body_b->type != BodyType::kStatic) {
                body_b->position += correction_vec * body_b->inv_mass;
            }
        }
    }
}

void PgsSolver::solve_contact(ContactPoint& cp, RigidBody& a, RigidBody& b, f32 dt) {
    (void)dt;
    if (a.type == BodyType::kStatic && b.type == BodyType::kStatic) return;

    Vec3 r_a = cp.position - a.position;
    Vec3 r_b = cp.position - b.position;

    Vec3 vel_a = a.linear_velocity + Vec3::cross(a.angular_velocity, r_a);
    Vec3 vel_b = b.linear_velocity + Vec3::cross(b.angular_velocity, r_b);
    Vec3 relative_vel = vel_b - vel_a;

    f32 vn = Vec3::dot(relative_vel, cp.normal);
    if (vn >= 0.0f) return;

    Vec3 normal = cp.normal;

    f32 inv_a = (a.type == BodyType::kStatic) ? 0.0f : a.inv_mass;
    f32 inv_b = (b.type == BodyType::kStatic) ? 0.0f : b.inv_mass;
    f32 inv_mass_sum = inv_a + inv_b;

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

    f32 j = -(1.0f + a.material.restitution * b.material.restitution) * vn / denom;

    f32 accumulated = cp.accumulated_normal_impulse;
    f32 j_old = accumulated;
    accumulated = std::max(0.0f, accumulated + j);
    j = accumulated - j_old;
    cp.accumulated_normal_impulse = accumulated;

    Vec3 impulse = normal * j;

    if (a.type != BodyType::kStatic) {
        a.linear_velocity -= impulse * a.inv_mass;
        Vec3 ang_impulse_a = Vec3::cross(r_a, impulse);
        a.angular_velocity.x -= a.inv_inertia_tensor.x * ang_impulse_a.x;
        a.angular_velocity.y -= a.inv_inertia_tensor.y * ang_impulse_a.y;
        a.angular_velocity.z -= a.inv_inertia_tensor.z * ang_impulse_a.z;
    }
    if (b.type != BodyType::kStatic) {
        b.linear_velocity += impulse * b.inv_mass;
        Vec3 ang_impulse_b = Vec3::cross(r_b, impulse);
        b.angular_velocity.x += b.inv_inertia_tensor.x * ang_impulse_b.x;
        b.angular_velocity.y += b.inv_inertia_tensor.y * ang_impulse_b.y;
        b.angular_velocity.z += b.inv_inertia_tensor.z * ang_impulse_b.z;
    }

    // ── Friction (tangent) impulse ────────────────────────
    // Recompute relative velocity after normal impulse
    vel_a = a.linear_velocity + Vec3::cross(a.angular_velocity, r_a);
    vel_b = b.linear_velocity + Vec3::cross(b.angular_velocity, r_b);
    relative_vel = vel_b - vel_a;

    // Tangent velocity: remove normal component
    f32 vt_n = Vec3::dot(relative_vel, normal);
    Vec3 tangent_vel = {relative_vel.x - vt_n*normal.x,
                        relative_vel.y - vt_n*normal.y,
                        relative_vel.z - vt_n*normal.z};
    f32 vt_len = std::sqrt(tangent_vel.x*tangent_vel.x + tangent_vel.y*tangent_vel.y + tangent_vel.z*tangent_vel.z);
    if (vt_len > 0.0001f) {
        Vec3 tangent_dir = {tangent_vel.x/vt_len, tangent_vel.y/vt_len, tangent_vel.z/vt_len};

        // Friction impulse needed to stop tangent motion
        Vec3 cross_ta = Vec3::cross(r_a, tangent_dir);
        Vec3 cross_tb = Vec3::cross(r_b, tangent_dir);
        f32 term_ta = (a.type == BodyType::kStatic) ? 0.0f :
            (a.inv_inertia_tensor.x * cross_ta.x * cross_ta.x +
             a.inv_inertia_tensor.y * cross_ta.y * cross_ta.y +
             a.inv_inertia_tensor.z * cross_ta.z * cross_ta.z);
        f32 term_tb = (b.type == BodyType::kStatic) ? 0.0f :
            (b.inv_inertia_tensor.x * cross_tb.x * cross_tb.x +
             b.inv_inertia_tensor.y * cross_tb.y * cross_tb.y +
             b.inv_inertia_tensor.z * cross_tb.z * cross_tb.z);
        f32 denom_t = inv_mass_sum + term_ta + term_tb;
        if (denom_t > 0.0f) {
            f32 jt = -vt_len / denom_t;
            // Coulomb limit: |friction| <= mu * accumulated_normal
            f32 mu = a.material.friction * b.material.friction;
            f32 jt_max = mu * cp.accumulated_normal_impulse;
            if (jt > jt_max) jt = jt_max;
            if (jt < -jt_max) jt = -jt_max;
            Vec3 friction_impulse = {tangent_dir.x * jt, tangent_dir.y * jt, tangent_dir.z * jt};
            if (a.type != BodyType::kStatic) {
                a.linear_velocity = {a.linear_velocity.x - friction_impulse.x * a.inv_mass,
                                     a.linear_velocity.y - friction_impulse.y * a.inv_mass,
                                     a.linear_velocity.z - friction_impulse.z * a.inv_mass};
                Vec3 fa = Vec3::cross(r_a, friction_impulse);
                a.angular_velocity.x -= a.inv_inertia_tensor.x * fa.x;
                a.angular_velocity.y -= a.inv_inertia_tensor.y * fa.y;
                a.angular_velocity.z -= a.inv_inertia_tensor.z * fa.z;
            }
            if (b.type != BodyType::kStatic) {
                b.linear_velocity = {b.linear_velocity.x + friction_impulse.x * b.inv_mass,
                                     b.linear_velocity.y + friction_impulse.y * b.inv_mass,
                                     b.linear_velocity.z + friction_impulse.z * b.inv_mass};
                Vec3 fb = Vec3::cross(r_b, friction_impulse);
                b.angular_velocity.x += b.inv_inertia_tensor.x * fb.x;
                b.angular_velocity.y += b.inv_inertia_tensor.y * fb.y;
                b.angular_velocity.z += b.inv_inertia_tensor.z * fb.z;
            }
        }
    }
}

} // namespace okn::physics
