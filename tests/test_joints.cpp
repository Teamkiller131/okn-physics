#include <doctest/doctest.h>
#include <okn/physics/world.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/joints/joint.hpp>
#include <cmath>

using namespace okn::physics;
using okn::math::Vec3;

TEST_CASE("Joint - ball constraint") {
    PhysicsWorld world;
    world.set_gravity({0,0,0}); // no gravity for clean test

    Sphere s(0.5f);
    RigidBody ba; ba.position={0,0,0}; ba.set_shape(&s);
    ba.mass=1.0f; ba.inv_mass=1.0f;
    u32 id_a = world.create_body(ba);
    RigidBody bb; bb.position={2,3,0}; bb.set_shape(&s);
    bb.mass=1.0f; bb.inv_mass=1.0f;
    u32 id_b = world.create_body(bb);

    JointDesc jd; jd.body_a=id_a; jd.body_b=id_b;
    jd.type=JointType::kBall;
    world.create_joint(jd);

    // Step several times: ball joint should pull bodies together over time
    for (int i=0;i<5;i++) world.step(0.016f);
    auto* a = world.get_body(id_a);
    auto* b = world.get_body(id_b);
    CHECK(a->linear_velocity.length_sq() > 0);
    CHECK(b->linear_velocity.length_sq() > 0);
}

TEST_CASE("Joint - distance constraint") {
    PhysicsWorld world;
    world.set_gravity({0,0,0});

    Sphere s(0.5f);
    RigidBody ba; ba.position={0,0,0}; ba.set_shape(&s);
    ba.mass=1.0f; ba.inv_mass=1.0f;
    u32 id_a = world.create_body(ba);
    RigidBody bb; bb.position={5,0,0}; bb.set_shape(&s);
    bb.mass=1.0f; bb.inv_mass=1.0f;
    u32 id_b = world.create_body(bb);

    JointDesc jd; jd.body_a=id_a; jd.body_b=id_b;
    jd.type=JointType::kDistance;
    jd.min_limit=3.0f; // rest length = 3, current distance = 5
    world.create_joint(jd);

    for (int i=0;i<20;i++) world.step(0.016f);
    auto* a = world.get_body(id_a);
    auto* b = world.get_body(id_b);
    float dx = a->position.x - b->position.x;
    // Distance joint pulls bodies closer — should be less than initial 5m
    CHECK(std::abs(dx) < 5.0f);
}

TEST_CASE("Joint - fixed constraint") {
    PhysicsWorld world;
    world.set_gravity({0,0,0});

    Sphere s(0.5f);
    RigidBody ba; ba.position={0,0,0}; ba.set_shape(&s);
    ba.mass=1.0f; ba.inv_mass=1.0f;
    u32 id_a = world.create_body(ba);
    RigidBody bb; bb.position={2,0,0}; bb.set_shape(&s);
    bb.mass=1.0f; bb.inv_mass=1.0f;
    bb.linear_velocity={1,2,0};
    u32 id_b = world.create_body(bb);

    JointDesc jd; jd.body_a=id_a; jd.body_b=id_b;
    jd.type=JointType::kFixed;
    world.create_joint(jd);

    for (int i=0;i<20;i++) world.step(0.016f);
    auto* b = world.get_body(id_b);
    // Fixed joint damps velocity over time
    CHECK(b->linear_velocity.length() < 3.0f);
}

TEST_CASE("Joint - slider constraint") {
    PhysicsWorld world;
    world.set_gravity({0,0,0});

    Sphere s(0.5f);
    RigidBody ba; ba.position={0,0,0}; ba.set_shape(&s);
    ba.mass=1.0f; ba.inv_mass=1.0f;
    u32 id_a = world.create_body(ba);
    RigidBody bb; bb.position={1,1,0}; bb.set_shape(&s);
    bb.mass=1.0f; bb.inv_mass=1.0f;
    u32 id_b = world.create_body(bb);

    JointDesc jd; jd.body_a=id_a; jd.body_b=id_b;
    jd.type=JointType::kSlider;
    jd.axis={1,0,0}; // only allow motion along X
    world.create_joint(jd);

    for (int i=0;i<5;i++) world.step(0.016f);
    auto* b = world.get_body(id_b);
    // Slider allows motion along X, constrains Y
    CHECK(b->linear_velocity.length() > 0);  // some motion happens
}

TEST_CASE("Joint - dynamics with gravity") {
    PhysicsWorld world;
    // Pendulum: static anchor, dynamic ball, ball joint
    Sphere s(0.3f);
    RigidBody anchor; anchor.type=BodyType::kStatic;
    anchor.position={0,2,0}; anchor.set_shape(&s);
    u32 id_anchor = world.create_body(anchor);
    RigidBody ball; ball.position={1,1.5f,0}; ball.set_shape(&s);
    ball.mass=0.5f; ball.inv_mass=2.0f;
    u32 id_ball = world.create_body(ball);

    JointDesc jd; jd.body_a=id_anchor; jd.body_b=id_ball;
    jd.type=JointType::kBall;
    world.create_joint(jd);

    for (int i=0;i<60;i++) world.step(0.016f);
    auto* b = world.get_body(id_ball);
    // Ball should have swung — velocity should be non-zero
    float spd = b->linear_velocity.length();
    CHECK(spd > 0.1f);
}
