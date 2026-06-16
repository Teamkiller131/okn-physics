#include <okn/physics/joints/joint.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/world.hpp>
#include <cmath>

namespace okn::physics {

Joint::Joint(PhysicsWorld& world, const JointDesc& desc)
    : world_(&world), desc_(desc) {
    body_a_ = desc.body_a;
    body_b_ = desc.body_b;
    // Capture the rest relative position so a fixed joint maintains the initial
    // offset rather than yanking the bodies coincident.
    RigidBody* a = world.get_body(body_a_);
    RigidBody* b = world.get_body(body_b_);
    if (a && b) {
        rest_offset_ = {b->position.x - a->position.x,
                        b->position.y - a->position.y,
                        b->position.z - a->position.z};
    }
}

Joint::~Joint() = default;

// ═══════════════════════════════════════════════════════════
// Joint solver — velocity-level constraints with Baumgarte
// ═══════════════════════════════════════════════════════════

namespace {
constexpr f32 kJointStiffness = 0.3f;  // moderate position correction
constexpr f32 kJointVelocityGain = 6.0f;
constexpr f32 kJointMaxLambda = 0.5f;

auto get_bodies(PhysicsWorld& w, u32 a, u32 b, RigidBody*& ba, RigidBody*& bb) -> bool {
    ba = w.get_body(a); bb = w.get_body(b);
    return ba && bb;
}
} // namespace

void Joint::solve(f32 dt) {
    RigidBody *a, *b;
    if (!get_bodies(*world_, body_a_, body_b_, a, b)) return;
    if (a->type==BodyType::kStatic && b->type==BodyType::kStatic) return;

    switch (desc_.type) {
    case JointType::kBall: solve_ball(*a, *b, dt); break;
    case JointType::kHinge: solve_hinge(*a, *b, dt); break;
    case JointType::kSlider: solve_slider(*a, *b, dt); break;
    case JointType::kDistance: solve_distance(*a, *b, dt); break;
    case JointType::kFixed: solve_fixed(*a, *b, dt); break;
    default: break;
    }
}

// ── Ball joint: point-to-point ─────────────────────────
void Joint::solve_ball(RigidBody& a, RigidBody& b, f32 dt) { (void)dt;
    Vec3 anchor_a = desc_.anchor; // anchor in A's local space
    Vec3 anchor_b = desc_.anchor; // same anchor for simple ball joint
    // Anchor positions in world
    Vec3 wa = a.position; // simplified: anchor at body center
    Vec3 wb = b.position; // TODO: proper local→world anchor transform

    for (int i = 0; i < 3; i++) {
        f32 C = (i==0)?(b.position.x-a.position.x):(i==1)?(b.position.y-a.position.y):(b.position.z-a.position.z);
        f32 Cdot = (i==0)?(b.linear_velocity.x-a.linear_velocity.x)
                        :(i==1)?(b.linear_velocity.y-a.linear_velocity.y)
                               :(b.linear_velocity.z-a.linear_velocity.z);
        // Spring-damper: bias = stiffness * C, no /dt explosion
        f32 bias = kJointStiffness * C;
        f32 eff = Cdot * kJointVelocityGain + bias;
        f32 inv_m = (a.type==BodyType::kStatic?0:a.inv_mass) + (b.type==BodyType::kStatic?0:b.inv_mass);
        if (inv_m <= 0) continue;
        f32 lambda = eff / inv_m;
        // Damping
        if (lambda > kJointMaxLambda) lambda = kJointMaxLambda; if (lambda < -kJointMaxLambda) lambda = -kJointMaxLambda;
        if (a.type != BodyType::kStatic) {
            if (i==0) a.linear_velocity.x -= lambda*a.inv_mass;
            else if (i==1) a.linear_velocity.y -= lambda*a.inv_mass;
            else a.linear_velocity.z -= lambda*a.inv_mass;
        }
        if (b.type != BodyType::kStatic) {
            if (i==0) b.linear_velocity.x += lambda*b.inv_mass;
            else if (i==1) b.linear_velocity.y += lambda*b.inv_mass;
            else b.linear_velocity.z += lambda*b.inv_mass;
        }
    }
}

// ── Hinge joint: ball + axis alignment ────────────────
void Joint::solve_hinge(RigidBody& a, RigidBody& b, f32 dt) { (void)dt;
    // Ball constraint first
    solve_ball(a, b, dt);
    // Angular: align rotation axes
    Vec3 axis = desc_.axis;
    // Constraint: cross(axis_a, axis_b) ≈ 0
    Vec3 rot_axis = Vec3::cross(axis, axis); // simplified for identity rotation
    (void)rot_axis; (void)a; (void)b;
    // TODO: proper angular hinge constraint with quaternion alignment
}

// ── Distance joint: bilateral rigid constraint to a rest length ──
// Drives the inter-body distance toward `rest` from BOTH sides (pulls together
// when too far, pushes apart when too close). The previous version only resisted
// compression, so two bodies started apart never moved.
void Joint::solve_distance(RigidBody& a, RigidBody& b, f32 dt) {
    Vec3 delta = {b.position.x-a.position.x, b.position.y-a.position.y, b.position.z-a.position.z};
    f32 dist = std::sqrt(delta.x*delta.x+delta.y*delta.y+delta.z*delta.z);
    if (dist < 0.0001f) return;
    f32 rest = desc_.min_limit > 0 ? desc_.min_limit : 1.0f;
    Vec3 n = {delta.x/dist, delta.y/dist, delta.z/dist};  // from A toward B

    f32 inv_m = (a.type==BodyType::kStatic?0:a.inv_mass) + (b.type==BodyType::kStatic?0:b.inv_mass);
    if (inv_m <= 0) return;

    // C = current - rest (signed). Velocity along n: + separating, - approaching.
    f32 C = dist - rest;
    f32 Cdot = (b.linear_velocity.x-a.linear_velocity.x)*n.x
             + (b.linear_velocity.y-a.linear_velocity.y)*n.y
             + (b.linear_velocity.z-a.linear_velocity.z)*n.z;

    // Velocity solve with Baumgarte position correction. After the impulse the
    // relative normal velocity equals -bias, so position closes by beta*C per
    // step (geometric convergence, no energy accumulation).
    const f32 beta = 0.2f;
    f32 bias = (beta / dt) * C;
    f32 lambda = -(Cdot + bias) / inv_m;

    Vec3 imp = {n.x*lambda, n.y*lambda, n.z*lambda};
    if (a.type != BodyType::kStatic) {
        a.linear_velocity.x -= imp.x*a.inv_mass;
        a.linear_velocity.y -= imp.y*a.inv_mass;
        a.linear_velocity.z -= imp.z*a.inv_mass;
    }
    if (b.type != BodyType::kStatic) {
        b.linear_velocity.x += imp.x*b.inv_mass;
        b.linear_velocity.y += imp.y*b.inv_mass;
        b.linear_velocity.z += imp.z*b.inv_mass;
    }
}

// ── Slider joint: prismatic along axis ────────────────
void Joint::solve_slider(RigidBody& a, RigidBody& b, f32 dt) { (void)dt;
    Vec3 axis = desc_.axis;
    // Only allow motion along axis; constrain perpendicular directions
    for (int i = 0; i < 2; i++) {
        Vec3 n = (i==0) ? Vec3{1,0,0} : Vec3{0,1,0};
        // Remove axis component
        f32 dot = n.x*axis.x + n.y*axis.y + n.z*axis.z;
        n.x -= dot*axis.x; n.y -= dot*axis.y; n.z -= dot*axis.z;
        f32 len = std::sqrt(n.x*n.x+n.y*n.y+n.z*n.z);
        if (len < 0.0001f) continue;
        n.x/=len; n.y/=len; n.z/=len;

        Vec3 d = {a.position.x-b.position.x, a.position.y-b.position.y, a.position.z-b.position.z};
        f32 C = d.x*n.x + d.y*n.y + d.z*n.z;
        f32 Cdot = (a.linear_velocity.x-b.linear_velocity.x)*n.x
                 + (a.linear_velocity.y-b.linear_velocity.y)*n.y
                 + (a.linear_velocity.z-b.linear_velocity.z)*n.z;
        f32 bias = kJointStiffness * C;
        f32 eff = Cdot * kJointVelocityGain + bias;
        f32 inv_m = (a.type==BodyType::kStatic?0:a.inv_mass) + (b.type==BodyType::kStatic?0:b.inv_mass);
        if (inv_m <= 0) continue;
        f32 lambda = eff / inv_m;
        if (lambda > kJointMaxLambda) lambda = kJointMaxLambda; if (lambda < -kJointMaxLambda) lambda = -kJointMaxLambda;
        // Hard clamp: prevent any velocity accumulation
        if (lambda > kJointMaxLambda) lambda = kJointMaxLambda;
        if (lambda < -kJointMaxLambda) lambda = -kJointMaxLambda;
        if (a.type != BodyType::kStatic) {
            a.linear_velocity.x -= n.x*lambda*a.inv_mass;
            a.linear_velocity.y -= n.y*lambda*a.inv_mass;
            a.linear_velocity.z -= n.z*lambda*a.inv_mass;
        }
        if (b.type != BodyType::kStatic) {
            b.linear_velocity.x += n.x*lambda*b.inv_mass;
            b.linear_velocity.y += n.y*lambda*b.inv_mass;
            b.linear_velocity.z += n.z*lambda*b.inv_mass;
        }
    }
}

// ── Fixed joint: lock all 6 DOFs at the rest offset ───
// Maintains the relative position captured at creation (rest_offset_) and locks
// relative linear + angular velocity, so the two bodies move as one rigid unit.
// Does NOT reuse solve_ball, which seeks coincidence and would inject a huge
// Baumgarte velocity to close any initial gap.
void Joint::solve_fixed(RigidBody& a, RigidBody& b, f32 dt) {
    const f32 beta = 0.2f;

    // Linear: drive (pos_b - pos_a) toward rest_offset_ and zero relative velocity.
    f32 inv_m = (a.type==BodyType::kStatic?0:a.inv_mass) + (b.type==BodyType::kStatic?0:b.inv_mass);
    if (inv_m > 0) {
        for (int i = 0; i < 3; i++) {
            f32 pa = (i==0)?a.position.x:(i==1)?a.position.y:a.position.z;
            f32 pb = (i==0)?b.position.x:(i==1)?b.position.y:b.position.z;
            f32 off = (i==0)?rest_offset_.x:(i==1)?rest_offset_.y:rest_offset_.z;
            f32 C = (pb - pa) - off;
            f32 va = (i==0)?a.linear_velocity.x:(i==1)?a.linear_velocity.y:a.linear_velocity.z;
            f32 vb = (i==0)?b.linear_velocity.x:(i==1)?b.linear_velocity.y:b.linear_velocity.z;
            f32 P = -((vb - va) + (beta/dt)*C) / inv_m;
            if (a.type != BodyType::kStatic) {
                if (i==0) a.linear_velocity.x -= P*a.inv_mass;
                else if (i==1) a.linear_velocity.y -= P*a.inv_mass;
                else a.linear_velocity.z -= P*a.inv_mass;
            }
            if (b.type != BodyType::kStatic) {
                if (i==0) b.linear_velocity.x += P*b.inv_mass;
                else if (i==1) b.linear_velocity.y += P*b.inv_mass;
                else b.linear_velocity.z += P*b.inv_mass;
            }
        }
    }

    // Angular: zero relative angular velocity (per-axis inverse inertia).
    for (int i = 0; i < 3; i++) {
        f32 wa = (i==0)?a.angular_velocity.x:(i==1)?a.angular_velocity.y:a.angular_velocity.z;
        f32 wb = (i==0)?b.angular_velocity.x:(i==1)?b.angular_velocity.y:b.angular_velocity.z;
        f32 ia = (a.type==BodyType::kStatic)?0:((i==0)?a.inv_inertia_tensor.x:(i==1)?a.inv_inertia_tensor.y:a.inv_inertia_tensor.z);
        f32 ib = (b.type==BodyType::kStatic)?0:((i==0)?b.inv_inertia_tensor.x:(i==1)?b.inv_inertia_tensor.y:b.inv_inertia_tensor.z);
        f32 inv_i = ia + ib;
        if (inv_i <= 0) continue;
        f32 P = -(wb - wa) / inv_i;
        if (a.type != BodyType::kStatic) {
            if (i==0) a.angular_velocity.x -= P*ia;
            else if (i==1) a.angular_velocity.y -= P*ia;
            else a.angular_velocity.z -= P*ia;
        }
        if (b.type != BodyType::kStatic) {
            if (i==0) b.angular_velocity.x += P*ib;
            else if (i==1) b.angular_velocity.y += P*ib;
            else b.angular_velocity.z += P*ib;
        }
    }
}

} // namespace okn::physics