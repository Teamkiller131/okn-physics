#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <vector>
#include <memory>

namespace okn::physics {

class RigidBody;
class PhysicsWorld;

struct JointDesc {
    u32 body_a = 0;
    u32 body_b = 0;
    Vec3 anchor{};
    Vec3 axis{1,0,0};
    JointType type = JointType::kBall;
    f32 min_limit = 0;
    f32 max_limit = 0;
};

class Joint {
public:
    Joint(PhysicsWorld& world, const JointDesc& desc);
    ~Joint();
    auto is_valid() const -> bool { return body_a_ != body_b_ || body_a_ != 0; }
    auto type() const -> JointType { return desc_.type; }
    auto body_a() const -> u32 { return body_a_; }
    auto body_b() const -> u32 { return body_b_; }

    // Solve velocity-level constraint with Baumgarte stabilization
    void solve(f32 dt);

private:
    PhysicsWorld* world_;
    JointDesc desc_;
    u32 body_a_ = 0;
    u32 body_b_ = 0;
    f32 accumulated_lambda_ = 0; // warm-start impulse across frames
    Vec3 rest_offset_{};         // (pos_b - pos_a) captured at creation (for fixed joint)

    void solve_ball(RigidBody& a, RigidBody& b, f32 dt);
    void solve_hinge(RigidBody& a, RigidBody& b, f32 dt);
    void solve_distance(RigidBody& a, RigidBody& b, f32 dt);
    void solve_slider(RigidBody& a, RigidBody& b, f32 dt);
    void solve_fixed(RigidBody& a, RigidBody& b, f32 dt);
};

} // namespace okn::physics
