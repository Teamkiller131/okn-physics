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

    // ── Phase 1: Bounce (one-shot per contact) ───────────
    for (auto* manifold : island_contacts) {
        RigidBody* ba = nullptr; RigidBody* bb = nullptr;
        for (auto* b : island) {
            if (b->body_id == manifold->body_a) ba = b;
            if (b->body_id == manifold->body_b) bb = b;
        }
        if (!ba || !bb) continue;
        for (auto& cp : manifold->points) apply_bounce(cp, *ba, *bb, dt);
    }

    // ── Phase 2: Friction (one-shot per contact) ─────────
    // Also outside PGS loop — applied once with proper Coulomb cap.
    for (auto* manifold : island_contacts) {
        RigidBody* ba = nullptr; RigidBody* bb = nullptr;
        for (auto* b : island) {
            if (b->body_id == manifold->body_a) ba = b;
            if (b->body_id == manifold->body_b) bb = b;
        }
        if (!ba || !bb) continue;
        for (auto& cp : manifold->points) apply_friction(cp, *ba, *bb, dt);
    }

    // ── Phase 3: PGS iterations (bias only) ──────────────
    for (u32 iter = 0; iter < config_.iterations; ++iter) {
        for (auto* manifold : island_contacts) {
            RigidBody* ba = nullptr; RigidBody* bb = nullptr;
            for (auto* b : island) {
                if (b->body_id == manifold->body_a) ba = b;
                if (b->body_id == manifold->body_b) bb = b;
            }
            if (!ba || !bb) continue;
            for (auto& cp : manifold->points) solve_contact(cp, *ba, *bb, dt);
        }
    }
    // ── Phase 4: Velocity clamping — prevent crossing contact plane ──
    for (auto* manifold : island_contacts) {
        RigidBody* ba = nullptr; RigidBody* bb = nullptr;
        for (auto* b : island) { if(b->body_id==manifold->body_a)ba=b; if(b->body_id==manifold->body_b)bb=b; }
        if(!ba||!bb)continue;
        for(auto& cp:manifold->points){
            if(cp.accumulated_normal_impulse <= 0.0f) continue; // any support force → enforce
            // 1. Velocity clamp: zero out approach component
            Vec3 ra = {cp.position.x-ba->position.x, cp.position.y-ba->position.y, cp.position.z-ba->position.z};
            Vec3 rb = {cp.position.x-bb->position.x, cp.position.y-bb->position.y, cp.position.z-bb->position.z};
            Vec3 va = ba->linear_velocity + Vec3::cross(ba->angular_velocity, ra);
            Vec3 vb = bb->linear_velocity + Vec3::cross(bb->angular_velocity, rb);
            f32 vn = (vb.x-va.x)*cp.normal.x + (vb.y-va.y)*cp.normal.y + (vb.z-va.z)*cp.normal.z;
            if (vn < 0.0f) {
                f32 ia = (ba->type==BodyType::kStatic)?0:ba->inv_mass;
                f32 ib = (bb->type==BodyType::kStatic)?0:bb->inv_mass;
                f32 isum = ia+ib; if(isum>0){
                    Vec3 imp = {cp.normal.x*(-vn/isum), cp.normal.y*(-vn/isum), cp.normal.z*(-vn/isum)};
                    if(ba->type!=BodyType::kStatic){ba->linear_velocity.x-=imp.x*ba->inv_mass;ba->linear_velocity.y-=imp.y*ba->inv_mass;ba->linear_velocity.z-=imp.z*ba->inv_mass;}
                    if(bb->type!=BodyType::kStatic){bb->linear_velocity.x+=imp.x*bb->inv_mass;bb->linear_velocity.y+=imp.y*bb->inv_mass;bb->linear_velocity.z+=imp.z*bb->inv_mass;}
                }
            }
            // 2. Position push: prevent integrator drift
            f32 pen = cp.penetration - config_.slop;
            if (pen > 0.0f) {
                f32 corr = (pen < 0.01f) ? pen : 0.01f;
                f32 ia = (ba->type==BodyType::kStatic)?0:ba->inv_mass;
                f32 ib = (bb->type==BodyType::kStatic)?0:bb->inv_mass;
                f32 isum = ia+ib; if(isum>0){
                    if(ba->type!=BodyType::kStatic){float w=ia/isum;ba->position.x-=cp.normal.x*corr*w;ba->position.y-=cp.normal.y*corr*w;ba->position.z-=cp.normal.z*corr*w;}
                    if(bb->type!=BodyType::kStatic){float w=ib/isum;bb->position.x+=cp.normal.x*corr*w;bb->position.y+=cp.normal.y*corr*w;bb->position.z+=cp.normal.z*corr*w;}
                }
            }
        }
    }
    // ── Phase 5: Micro position projection (prevents drift) ──
    for (auto* manifold : island_contacts) {
        RigidBody* ba = nullptr; RigidBody* bb = nullptr;
        for (auto* b : island) { if(b->body_id==manifold->body_a)ba=b; if(b->body_id==manifold->body_b)bb=b; }
        if(!ba||!bb)continue;
        for(auto& cp:manifold->points){
            if(cp.accumulated_normal_impulse<=0.0001f)continue;
            f32 pen=cp.penetration-config_.slop; if(pen<=0)continue;
            f32 corr=(pen<0.005f)?pen:0.005f;
            f32 ia=(ba->type==BodyType::kStatic)?0:ba->inv_mass;
            f32 ib=(bb->type==BodyType::kStatic)?0:bb->inv_mass;
            f32 isum=ia+ib; if(isum<=0)continue;
            if(ba->type!=BodyType::kStatic){float w=ia/isum;ba->position.x-=cp.normal.x*corr*w;ba->position.y-=cp.normal.y*corr*w;ba->position.z-=cp.normal.z*corr*w;}
            if(bb->type!=BodyType::kStatic){float w=ib/isum;bb->position.x+=cp.normal.x*corr*w;bb->position.y+=cp.normal.y*corr*w;bb->position.z+=cp.normal.z*corr*w;}
        }
    }
}

void PgsSolver::apply_bounce(ContactPoint& cp, RigidBody& a, RigidBody& b, f32 dt) {
    (void)dt;
    if (a.type == BodyType::kStatic && b.type == BodyType::kStatic) return;
    f32 rest = a.material.restitution * b.material.restitution;
    if (rest < 0.001f) return;

    Vec3 ra = {cp.position.x-a.position.x, cp.position.y-a.position.y, cp.position.z-a.position.z};
    Vec3 rb = {cp.position.x-b.position.x, cp.position.y-b.position.y, cp.position.z-b.position.z};
    Vec3 va = a.linear_velocity + Vec3::cross(a.angular_velocity, ra);
    Vec3 vb = b.linear_velocity + Vec3::cross(b.angular_velocity, rb);
    f32 vn = Vec3::dot({vb.x-va.x, vb.y-va.y, vb.z-va.z}, cp.normal);
    if (vn >= -1.0f) return;

    Vec3 n = cp.normal;
    f32 ia = (a.type==BodyType::kStatic)?0:a.inv_mass, ib = (b.type==BodyType::kStatic)?0:b.inv_mass;
    f32 isum = ia+ib; if(isum<=0)return;
    Vec3 ca=Vec3::cross(ra,n), cb=Vec3::cross(rb,n);
    f32 ta = (a.type==BodyType::kStatic)?0:(a.inv_inertia_tensor.x*ca.x*ca.x+a.inv_inertia_tensor.y*ca.y*ca.y+a.inv_inertia_tensor.z*ca.z*ca.z);
    f32 tb = (b.type==BodyType::kStatic)?0:(b.inv_inertia_tensor.x*cb.x*cb.x+b.inv_inertia_tensor.y*cb.y*cb.y+b.inv_inertia_tensor.z*cb.z*cb.z);
    f32 den = isum+ta+tb; if(den<=0)return;

    f32 j = -(1.0f+rest)*vn/den;
    // Initialize accumulated from bounce magnitude — friction needs normal force reference
    if(j > cp.accumulated_normal_impulse) cp.accumulated_normal_impulse = j;
    Vec3 imp = {n.x*j, n.y*j, n.z*j};
    if(a.type!=BodyType::kStatic){
        a.linear_velocity.x-=imp.x*a.inv_mass;a.linear_velocity.y-=imp.y*a.inv_mass;a.linear_velocity.z-=imp.z*a.inv_mass;
        Vec3 aa=Vec3::cross(ra,imp);a.angular_velocity.x-=a.inv_inertia_tensor.x*aa.x;a.angular_velocity.y-=a.inv_inertia_tensor.y*aa.y;a.angular_velocity.z-=a.inv_inertia_tensor.z*aa.z;
    }
    if(b.type!=BodyType::kStatic){
        b.linear_velocity.x+=imp.x*b.inv_mass;b.linear_velocity.y+=imp.y*b.inv_mass;b.linear_velocity.z+=imp.z*b.inv_mass;
        Vec3 ab=Vec3::cross(rb,imp);b.angular_velocity.x+=b.inv_inertia_tensor.x*ab.x;b.angular_velocity.y+=b.inv_inertia_tensor.y*ab.y;b.angular_velocity.z+=b.inv_inertia_tensor.z*ab.z;
    }
}

void PgsSolver::apply_friction(ContactPoint& cp, RigidBody& a, RigidBody& b, f32 dt) {
    (void)dt;
    if (a.type == BodyType::kStatic && b.type == BodyType::kStatic) return;
    // Only apply friction when there's normal support force (accumulated from previous frame)
    if (cp.accumulated_normal_impulse <= 0.0001f) return;

    Vec3 ra = {cp.position.x-a.position.x, cp.position.y-a.position.y, cp.position.z-a.position.z};
    Vec3 rb = {cp.position.x-b.position.x, cp.position.y-b.position.y, cp.position.z-b.position.z};
    Vec3 va = a.linear_velocity + Vec3::cross(a.angular_velocity, ra);
    Vec3 vb = b.linear_velocity + Vec3::cross(b.angular_velocity, rb);
    Vec3 rv = {vb.x-va.x, vb.y-va.y, vb.z-va.z};

    Vec3 n = cp.normal;
    f32 vn = Vec3::dot(rv, n);
    // Tangential velocity at contact
    Vec3 tv = {rv.x-vn*n.x, rv.y-vn*n.y, rv.z-vn*n.z};
    f32 tl = std::sqrt(tv.x*tv.x+tv.y*tv.y+tv.z*tv.z);
    if (tl < 0.0001f) return;

    Vec3 td = {tv.x/tl, tv.y/tl, tv.z/tl};
    f32 ia = (a.type==BodyType::kStatic)?0:a.inv_mass, ib = (b.type==BodyType::kStatic)?0:b.inv_mass;
    f32 isum = ia+ib; if(isum<=0)return;

    Vec3 cta=Vec3::cross(ra,td), ctb=Vec3::cross(rb,td);
    f32 tta = (a.type==BodyType::kStatic)?0:(a.inv_inertia_tensor.x*cta.x*cta.x+a.inv_inertia_tensor.y*cta.y*cta.y+a.inv_inertia_tensor.z*cta.z*cta.z);
    f32 ttb = (b.type==BodyType::kStatic)?0:(b.inv_inertia_tensor.x*ctb.x*ctb.x+b.inv_inertia_tensor.y*ctb.y*ctb.y+b.inv_inertia_tensor.z*ctb.z*ctb.z);
    f32 dent = isum+tta+ttb; if(dent<=0)return;

    f32 jt = -tl / dent;
    // Coulomb cap: |friction| <= mu * normal_force
    f32 mu = a.material.friction * b.material.friction;
    f32 jt_max = mu * cp.accumulated_normal_impulse;
    if (jt > jt_max) jt = jt_max;
    if (jt < -jt_max) jt = -jt_max;

    Vec3 fi = {td.x*jt, td.y*jt, td.z*jt}; // tangential only, no normal component
    if (a.type != BodyType::kStatic) {
        a.linear_velocity.x -= fi.x*a.inv_mass;
        a.linear_velocity.y -= fi.y*a.inv_mass;
        a.linear_velocity.z -= fi.z*a.inv_mass;
        Vec3 fa = Vec3::cross(ra, fi);
        a.angular_velocity.x -= a.inv_inertia_tensor.x*fa.x;
        a.angular_velocity.y -= a.inv_inertia_tensor.y*fa.y;
        a.angular_velocity.z -= a.inv_inertia_tensor.z*fa.z;
    }
    if (b.type != BodyType::kStatic) {
        b.linear_velocity.x += fi.x*b.inv_mass;
        b.linear_velocity.y += fi.y*b.inv_mass;
        b.linear_velocity.z += fi.z*b.inv_mass;
        Vec3 fb = Vec3::cross(rb, fi);
        b.angular_velocity.x += b.inv_inertia_tensor.x*fb.x;
        b.angular_velocity.y += b.inv_inertia_tensor.y*fb.y;
        b.angular_velocity.z += b.inv_inertia_tensor.z*fb.z;
    }
}

void PgsSolver::solve_contact(ContactPoint& cp, RigidBody& a, RigidBody& b, f32 dt) {
    // Bias only — bounce and friction handled in separate phases
    if (a.type == BodyType::kStatic && b.type == BodyType::kStatic) return;

    Vec3 ra = {cp.position.x-a.position.x, cp.position.y-a.position.y, cp.position.z-a.position.z};
    Vec3 rb = {cp.position.x-b.position.x, cp.position.y-b.position.y, cp.position.z-b.position.z};
    Vec3 va = a.linear_velocity + Vec3::cross(a.angular_velocity, ra);
    Vec3 vb = b.linear_velocity + Vec3::cross(b.angular_velocity, rb);
    Vec3 rv = {vb.x-va.x, vb.y-va.y, vb.z-va.z};
    f32 vn = Vec3::dot(rv, cp.normal);
    Vec3 n = cp.normal;

    f32 ia = (a.type==BodyType::kStatic)?0:a.inv_mass, ib = (b.type==BodyType::kStatic)?0:b.inv_mass;
    f32 isum = ia+ib; if(isum<=0)return;
    Vec3 ca=Vec3::cross(ra,n), cb=Vec3::cross(rb,n);
    f32 ta = (a.type==BodyType::kStatic)?0:(a.inv_inertia_tensor.x*ca.x*ca.x+a.inv_inertia_tensor.y*ca.y*ca.y+a.inv_inertia_tensor.z*ca.z*ca.z);
    f32 tb = (b.type==BodyType::kStatic)?0:(b.inv_inertia_tensor.x*cb.x*cb.x+b.inv_inertia_tensor.y*cb.y*cb.y+b.inv_inertia_tensor.z*cb.z*cb.z);
    f32 den = isum+ta+tb; if(den<=0)return;

    f32 excess = cp.penetration - config_.slop;
    f32 bias = 0;
    if (excess > 0) { bias = config_.baumgarte*excess/dt; if(bias>6)bias=6; }
    if (vn >= 0 && excess <= 0) return;
    f32 target = bias;
    f32 need = target - vn;
    if (need <= 0) return;

    f32 j = need/den;
    f32 old = cp.accumulated_normal_impulse;
    cp.accumulated_normal_impulse = std::max(0.0f, old+j);
    j = cp.accumulated_normal_impulse - old;
    if (j <= 0) return;

    Vec3 imp = {n.x*j, n.y*j, n.z*j};
    if(a.type!=BodyType::kStatic){
        a.linear_velocity.x-=imp.x*a.inv_mass;a.linear_velocity.y-=imp.y*a.inv_mass;a.linear_velocity.z-=imp.z*a.inv_mass;
        Vec3 aa=Vec3::cross(ra,imp);a.angular_velocity.x-=a.inv_inertia_tensor.x*aa.x;a.angular_velocity.y-=a.inv_inertia_tensor.y*aa.y;a.angular_velocity.z-=a.inv_inertia_tensor.z*aa.z;
    }
    if(b.type!=BodyType::kStatic){
        b.linear_velocity.x+=imp.x*b.inv_mass;b.linear_velocity.y+=imp.y*b.inv_mass;b.linear_velocity.z+=imp.z*b.inv_mass;
        Vec3 ab=Vec3::cross(rb,imp);b.angular_velocity.x+=b.inv_inertia_tensor.x*ab.x;b.angular_velocity.y+=b.inv_inertia_tensor.y*ab.y;b.angular_velocity.z+=b.inv_inertia_tensor.z*ab.z;
    }
}

} // namespace okn::physics
