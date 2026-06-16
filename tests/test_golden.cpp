// test_golden.cpp — Golden behavioral tests for the physics solver.
//
// PURPOSE: an objective pass/fail signal so the solver can be developed by
// measurement instead of by eyeballing. Each case encodes one stability
// property that has historically broken (sink-through, jitter, stack
// collapse, tunneling, energy injection). Unlike the older stack test,
// EVERY body here has a real collision shape attached — without a shape the
// narrow-phase produces no contacts and the test is vacuous.
//
// Run just these:  okn-physics_tests.exe --test-case="golden:*"

#include <doctest/doctest.h>
#include <okn/physics/world.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/joints/joint.hpp>
#include <cmath>

using namespace okn::physics;

namespace {

constexpr f32 kDt = 1.0f / 60.0f;

// Step the world n times.
void run(PhysicsWorld& world, int steps) {
    for (int i = 0; i < steps; ++i) world.step(kDt);
}

// A dynamic body with unit mass and a sensible inertia tensor.
RigidBody dynamic_at(const Vec3& pos) {
    RigidBody b;
    b.type = BodyType::kDynamic;
    b.position = pos;
    b.mass = 1.0f;
    b.inv_mass = 1.0f;
    b.inertia_tensor = Vec3{1.0f, 1.0f, 1.0f};
    b.inv_inertia_tensor = Vec3{1.0f, 1.0f, 1.0f};
    return b;
}

f32 speed(const RigidBody* b) { return std::sqrt(b->linear_velocity.length_sq()); }

} // namespace

// A sphere dropped onto the ground must come to rest ~one radius above the
// surface: it must NOT sink through, and it must NOT keep bouncing/jittering.
TEST_CASE("golden: sphere settles on ground") {
    PhysicsWorld world;
    world.set_gravity({0.0f, -9.81f, 0.0f});

    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};   // top surface at y = 0
    RigidBody ground;
    ground.type = BodyType::kStatic;
    ground.position = {0.0f, -0.5f, 0.0f};
    ground.inv_mass = 0.0f;
    ground.set_shape(&ground_shape);
    world.create_body(ground);

    Sphere sphere_shape{0.5f};
    RigidBody body = dynamic_at({0.0f, 3.0f, 0.0f});
    body.set_shape(&sphere_shape);
    u32 id = world.create_body(body);

    run(world, 300);  // 5 seconds

    auto* s = world.get_body(id);
    REQUIRE(s != nullptr);
    CHECK_MESSAGE(s->position.y > 0.45f, "sphere sank into the ground: y=", s->position.y);
    CHECK_MESSAGE(s->position.y < 0.60f, "sphere floating / still bouncing: y=", s->position.y);
    CHECK_MESSAGE(speed(s) < 0.10f, "sphere never came to rest: |v|=", speed(s));
}

// A box dropped onto the ground must rest with its center ~half-extent above
// the surface, flat and still.
TEST_CASE("golden: box settles on ground") {
    PhysicsWorld world;
    world.set_gravity({0.0f, -9.81f, 0.0f});

    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground;
    ground.type = BodyType::kStatic;
    ground.position = {0.0f, -0.5f, 0.0f};
    ground.inv_mass = 0.0f;
    ground.set_shape(&ground_shape);
    world.create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody body = dynamic_at({0.0f, 3.0f, 0.0f});
    body.set_shape(&box_shape);
    u32 id = world.create_body(body);

    run(world, 300);

    auto* b = world.get_body(id);
    REQUIRE(b != nullptr);
    CHECK_MESSAGE(b->position.y > 0.45f, "box sank into the ground: y=", b->position.y);
    CHECK_MESSAGE(b->position.y < 0.60f, "box floating / bouncing: y=", b->position.y);
    CHECK_MESSAGE(speed(b) < 0.10f, "box never came to rest: |v|=", speed(b));
}

// Three boxes stacked must stay stacked: order preserved, each near its
// resting height, none launched away. This is the real stack test (with shapes).
TEST_CASE("golden: box stack stays stacked") {
    PhysicsWorld world;
    world.set_gravity({0.0f, -9.81f, 0.0f});

    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground;
    ground.type = BodyType::kStatic;
    ground.position = {0.0f, -0.5f, 0.0f};
    ground.inv_mass = 0.0f;
    ground.set_shape(&ground_shape);
    world.create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    const f32 rest_y[3] = {0.5f, 1.5f, 2.5f};
    u32 ids[3];
    // Start slightly above the resting heights so the stack settles by 1 gap.
    for (int i = 0; i < 3; ++i) {
        RigidBody b = dynamic_at({0.0f, rest_y[i] + 0.1f, 0.0f});
        b.set_shape(&box_shape);
        ids[i] = world.create_body(b);
    }

    run(world, 400);

    const RigidBody* b[3];
    for (int i = 0; i < 3; ++i) {
        b[i] = world.get_body(ids[i]);
        REQUIRE(b[i] != nullptr);
    }
    // Order preserved (no interpenetration swap, no launch).
    CHECK_MESSAGE(b[1]->position.y > b[0]->position.y, "stack order broke 0<1");
    CHECK_MESSAGE(b[2]->position.y > b[1]->position.y, "stack order broke 1<2");
    // Each box near its resting height (catches sink and explosion).
    for (int i = 0; i < 3; ++i) {
        CHECK_MESSAGE(std::abs(b[i]->position.y - rest_y[i]) < 0.20f,
                      "box ", i, " off resting height: y=", b[i]->position.y);
        CHECK_MESSAGE(std::abs(b[i]->position.x) < 0.20f,
                      "box ", i, " slid sideways: x=", b[i]->position.x);
    }
}

// A fast body aimed at a thin wall must not pass through it (tunneling / CCD).
TEST_CASE("golden: fast sphere does not tunnel through wall") {
    PhysicsWorld world;
    world.set_gravity({0.0f, 0.0f, 0.0f});  // isolate horizontal motion

    Box wall_shape{Vec3{0.2f, 5.0f, 5.0f}};  // thin wall at x = 0
    RigidBody wall;
    wall.type = BodyType::kStatic;
    wall.position = {0.0f, 0.0f, 0.0f};
    wall.inv_mass = 0.0f;
    wall.set_shape(&wall_shape);
    world.create_body(wall);

    Sphere sphere_shape{0.5f};
    RigidBody body = dynamic_at({-5.0f, 0.0f, 0.0f});
    body.linear_velocity = {200.0f, 0.0f, 0.0f};  // ~3.3 units/step >> wall thickness
    body.ccd_enabled = true;
    body.set_shape(&sphere_shape);
    u32 id = world.create_body(body);

    run(world, 120);

    auto* s = world.get_body(id);
    REQUIRE(s != nullptr);
    CHECK_MESSAGE(s->position.x < 0.8f,
                  "sphere tunneled through the wall: x=", s->position.x);
}

// A box already at rest must STAY at rest for a long time — no energy injection,
// no slow drift, no sudden launch.
TEST_CASE("golden: resting box does not explode") {
    PhysicsWorld world;
    world.set_gravity({0.0f, -9.81f, 0.0f});

    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground;
    ground.type = BodyType::kStatic;
    ground.position = {0.0f, -0.5f, 0.0f};
    ground.inv_mass = 0.0f;
    ground.set_shape(&ground_shape);
    world.create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody body = dynamic_at({0.0f, 0.5f, 0.0f});  // start exactly at rest height
    body.set_shape(&box_shape);
    u32 id = world.create_body(body);

    run(world, 600);  // 10 seconds

    auto* b = world.get_body(id);
    REQUIRE(b != nullptr);
    CHECK_MESSAGE(speed(b) < 0.10f, "resting box gained energy: |v|=", speed(b));
    CHECK_MESSAGE(std::abs(b->position.y - 0.5f) < 0.10f,
                  "resting box drifted vertically: y=", b->position.y);
    CHECK_MESSAGE(std::abs(b->position.x) < 0.10f,
                  "resting box drifted horizontally: x=", b->position.x);
}

// Free-fall (no contacts) must track the analytic solution closely — guards the
// integrator itself so contact bugs are not confused with integration bugs.
TEST_CASE("golden: free fall matches analytic") {
    PhysicsWorld world;
    world.set_gravity({0.0f, -9.81f, 0.0f});

    RigidBody body = dynamic_at({0.0f, 100.0f, 0.0f});  // no shape => no contacts
    u32 id = world.create_body(body);

    const int steps = 60;
    run(world, steps);

    const f32 t = steps * kDt;
    const f32 expected_y = 100.0f - 0.5f * 9.81f * t * t;
    auto* b = world.get_body(id);
    REQUIRE(b != nullptr);
    // Semi-implicit Euler overshoots slightly; allow a small absolute margin.
    CHECK_MESSAGE(std::abs(b->position.y - expected_y) < 0.25f,
                  "free fall off analytic: y=", b->position.y, " expected~", expected_y);
}

// A distance joint must pull two separated bodies toward its rest length (and
// not just resist compression). Guards the bilateral distance constraint.
TEST_CASE("golden: distance joint converges to rest length") {
    PhysicsWorld world;
    world.set_gravity({0.0f, 0.0f, 0.0f});

    Sphere shape{0.5f};
    RigidBody a = dynamic_at({0.0f, 0.0f, 0.0f}); a.set_shape(&shape);
    RigidBody b = dynamic_at({5.0f, 0.0f, 0.0f}); b.set_shape(&shape);
    u32 ia = world.create_body(a);
    u32 ib = world.create_body(b);

    JointDesc jd; jd.body_a = ia; jd.body_b = ib;
    jd.type = JointType::kDistance; jd.min_limit = 3.0f;  // rest length 3
    world.create_joint(jd);

    run(world, 200);

    auto* pa = world.get_body(ia);
    auto* pb = world.get_body(ib);
    REQUIRE(pa != nullptr); REQUIRE(pb != nullptr);
    f32 dist = Vec3::distance(pa->position, pb->position);
    CHECK_MESSAGE(std::abs(dist - 3.0f) < 0.2f,
                  "distance joint did not reach rest length: dist=", dist);
}

// A fixed joint must move both bodies as one rigid unit: maintain the initial
// offset and share velocity, never amplify it. Guards the fixed constraint.
TEST_CASE("golden: fixed joint holds bodies rigid") {
    PhysicsWorld world;
    world.set_gravity({0.0f, 0.0f, 0.0f});

    Sphere shape{0.5f};
    RigidBody a = dynamic_at({0.0f, 0.0f, 0.0f}); a.set_shape(&shape);
    RigidBody b = dynamic_at({2.0f, 0.0f, 0.0f}); b.set_shape(&shape);
    b.linear_velocity = {1.0f, 2.0f, 0.0f};  // only B is kicked
    u32 ia = world.create_body(a);
    u32 ib = world.create_body(b);

    JointDesc jd; jd.body_a = ia; jd.body_b = ib; jd.type = JointType::kFixed;
    world.create_joint(jd);

    run(world, 120);

    auto* pa = world.get_body(ia);
    auto* pb = world.get_body(ib);
    REQUIRE(pa != nullptr); REQUIRE(pb != nullptr);
    f32 dist = Vec3::distance(pa->position, pb->position);
    CHECK_MESSAGE(std::abs(dist - 2.0f) < 0.30f, "fixed joint offset drifted: dist=", dist);
    f32 rel = Vec3::distance(pa->linear_velocity, pb->linear_velocity);
    CHECK_MESSAGE(rel < 0.30f, "fixed joint bodies not rigid: relvel=", rel);
    CHECK_MESSAGE(speed(pb) < 3.0f, "fixed joint velocity exploded: |v|=", speed(pb));
}

// KNOWN LIMITATION (marked may_fail so it does not red the suite): a box resting
// with partial horizontal overlap (COM over the support) should stay stacked, but
// the current single-pass PGS cannot hold the off-centre contact torque — the pair
// tips ~45deg and slides apart. Tracked as the Phase-2 solver upgrade (TGS: split
// velocity/position passes, contact-ID warm starting). Re-enable as a hard test
// once that lands. Exercises clipped-manifold reduction + off-centre stacking.
TEST_CASE("golden: offset box stack stays put" * doctest::may_fail()) {
    PhysicsWorld world;
    world.set_gravity({0.0f, -9.81f, 0.0f});

    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground;
    ground.type = BodyType::kStatic; ground.position = {0.0f, -0.5f, 0.0f};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    world.create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody b0 = dynamic_at({0.0f, 0.6f, 0.0f}); b0.set_shape(&box_shape);
    RigidBody b1 = dynamic_at({0.3f, 1.6f, 0.0f}); b1.set_shape(&box_shape);  // shifted +0.3 x
    u32 i0 = world.create_body(b0);
    u32 i1 = world.create_body(b1);

    run(world, 400);

    auto* p0 = world.get_body(i0);
    auto* p1 = world.get_body(i1);
    REQUIRE(p0 != nullptr); REQUIRE(p1 != nullptr);
    CHECK_MESSAGE(p1->position.y > p0->position.y, "offset stack collapsed (order)");
    CHECK_MESSAGE(std::abs(p0->position.y - 0.5f) < 0.20f, "bottom box off height: y=", p0->position.y);
    CHECK_MESSAGE(p1->position.y > 1.20f, "top box sank: y=", p1->position.y);
    CHECK_MESSAGE(speed(p1) < 0.20f, "offset stack not settled: |v|=", speed(p1));
}

// A heavy box (10x mass) resting on a light box must not crush it through the
// ground — a solver mass-ratio stress test.
TEST_CASE("golden: heavy box rests on light box") {
    PhysicsWorld world;
    world.set_gravity({0.0f, -9.81f, 0.0f});

    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground;
    ground.type = BodyType::kStatic; ground.position = {0.0f, -0.5f, 0.0f};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    world.create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody light = dynamic_at({0.0f, 0.5f, 0.0f}); light.set_shape(&box_shape);
    RigidBody heavy = dynamic_at({0.0f, 1.5f, 0.0f});
    heavy.mass = 10.0f; heavy.inv_mass = 0.1f;
    heavy.inertia_tensor = Vec3{10.0f, 10.0f, 10.0f};
    heavy.inv_inertia_tensor = Vec3{0.1f, 0.1f, 0.1f};
    heavy.set_shape(&box_shape);
    u32 il = world.create_body(light);
    u32 ih = world.create_body(heavy);

    run(world, 500);

    auto* pl = world.get_body(il);
    auto* ph = world.get_body(ih);
    REQUIRE(pl != nullptr); REQUIRE(ph != nullptr);
    CHECK_MESSAGE(ph->position.y > pl->position.y, "heavy box punched through light box");
    CHECK_MESSAGE(pl->position.y > 0.30f, "light box crushed through ground: y=", pl->position.y);
    CHECK_MESSAGE(speed(pl) < 0.30f, "mass-ratio stack not settled: |v|=", speed(pl));
}

// A box dropped tilted 30 degrees (COM over its base) must rock back flat and
// come to rest, not tunnel or explode. Exercises the OBB edge contact path.
TEST_CASE("golden: tilted box settles") {
    PhysicsWorld world;
    world.set_gravity({0.0f, -9.81f, 0.0f});

    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground;
    ground.type = BodyType::kStatic; ground.position = {0.0f, -0.5f, 0.0f};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    world.create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody body = dynamic_at({0.0f, 1.5f, 0.0f});
    // 30 deg about Z: quat = (0, 0, sin(15deg), cos(15deg))
    body.rotation = okn::math::Quat{0.0f, 0.0f, 0.2588190f, 0.9659258f};
    body.set_shape(&box_shape);
    u32 id = world.create_body(body);

    run(world, 500);

    auto* b = world.get_body(id);
    REQUIRE(b != nullptr);
    CHECK_MESSAGE(b->position.y > 0.30f, "tilted box sank/tunneled: y=", b->position.y);
    CHECK_MESSAGE(b->position.y < 1.00f, "tilted box hovering: y=", b->position.y);
    CHECK_MESSAGE(speed(b) < 0.30f, "tilted box never settled: |v|=", speed(b));
}
