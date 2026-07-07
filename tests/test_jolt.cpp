// Behavioral tests for the Jolt-backed IPhysicsWorld. These run the same scenarios
// as the native golden harness, including the stacking / offset / mass-ratio cases
// the native solver could not hold.

#include <doctest/doctest.h>
#include <okn/physics/impl/physics_factory.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/detection/trigger_volume.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/shapes/capsule.hpp>
#include <okn/physics/shapes/mesh.hpp>
#include <cmath>
#include <vector>

using namespace okn::physics;

namespace {

constexpr f32 kDt = 1.0f / 60.0f;

RigidBody dyn_at(const Vec3& p) {
    RigidBody b;
    b.type = BodyType::kDynamic;
    b.position = p;
    b.mass = 1.0f; b.inv_mass = 1.0f;
    b.inertia_tensor = {1, 1, 1}; b.inv_inertia_tensor = {1, 1, 1};
    return b;
}

f32 speed(const RigidBody* b) { return std::sqrt(b->linear_velocity.length_sq()); }

} // namespace

TEST_CASE("jolt: box settles on ground") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});
    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground; ground.type = BodyType::kStatic; ground.position = {0, -0.5f, 0};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    world->create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody b = dyn_at({0.0f, 3.0f, 0.0f}); b.set_shape(&box_shape);
    u32 id = world->create_body(b);

    for (int i = 0; i < 300; ++i) world->step(kDt);
    auto* p = world->get_body(id);
    REQUIRE(p != nullptr);
    CHECK_MESSAGE(p->position.y > 0.45f, "box sank: y=", p->position.y);
    CHECK_MESSAGE(p->position.y < 0.60f, "box floating: y=", p->position.y);
    CHECK_MESSAGE(speed(p) < 0.10f, "box not settled: |v|=", speed(p));
}

TEST_CASE("jolt: 3-box stack stays stacked") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});
    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground; ground.type = BodyType::kStatic; ground.position = {0, -0.5f, 0};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    world->create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    const f32 rest_y[3] = {0.5f, 1.5f, 2.5f};
    u32 ids[3];
    for (int i = 0; i < 3; ++i) {
        RigidBody b = dyn_at({0.0f, rest_y[i] + 0.1f, 0.0f}); b.set_shape(&box_shape);
        ids[i] = world->create_body(b);
    }
    for (int i = 0; i < 400; ++i) world->step(kDt);

    const RigidBody* b[3];
    for (int i = 0; i < 3; ++i) { b[i] = world->get_body(ids[i]); REQUIRE(b[i] != nullptr); }
    CHECK(b[1]->position.y > b[0]->position.y);
    CHECK(b[2]->position.y > b[1]->position.y);
    for (int i = 0; i < 3; ++i) {
        CHECK_MESSAGE(std::abs(b[i]->position.y - rest_y[i]) < 0.15f, "box ", i, " y=", b[i]->position.y);
    }
}

TEST_CASE("jolt: offset box stack stays put") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});
    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground; ground.type = BodyType::kStatic; ground.position = {0, -0.5f, 0};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    world->create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody b0 = dyn_at({0.0f, 0.6f, 0.0f}); b0.set_shape(&box_shape);
    RigidBody b1 = dyn_at({0.3f, 1.6f, 0.0f}); b1.set_shape(&box_shape);
    u32 i0 = world->create_body(b0);
    u32 i1 = world->create_body(b1);
    for (int i = 0; i < 400; ++i) world->step(kDt);

    auto* p0 = world->get_body(i0);
    auto* p1 = world->get_body(i1);
    REQUIRE(p0 != nullptr); REQUIRE(p1 != nullptr);
    CHECK_MESSAGE(p1->position.y > 1.30f, "top box sank: y=", p1->position.y);
    CHECK_MESSAGE(std::abs(p0->position.y - 0.5f) < 0.15f, "bottom off height: y=", p0->position.y);
    CHECK_MESSAGE(std::abs(p0->position.x) < 0.20f, "bottom slid: x=", p0->position.x);
    CHECK_MESSAGE(speed(p1) < 0.20f, "not settled: |v|=", speed(p1));
}

TEST_CASE("jolt: heavy box rests on light box") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});
    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground; ground.type = BodyType::kStatic; ground.position = {0, -0.5f, 0};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    world->create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody light = dyn_at({0.0f, 0.5f, 0.0f}); light.set_shape(&box_shape);
    RigidBody heavy = dyn_at({0.0f, 1.5f, 0.0f});
    heavy.mass = 10.0f; heavy.inv_mass = 0.1f; heavy.set_shape(&box_shape);
    u32 il = world->create_body(light);
    u32 ih = world->create_body(heavy);
    for (int i = 0; i < 500; ++i) world->step(kDt);

    auto* pl = world->get_body(il);
    auto* ph = world->get_body(ih);
    REQUIRE(pl != nullptr); REQUIRE(ph != nullptr);
    CHECK_MESSAGE(ph->position.y > pl->position.y, "heavy punched through light");
    CHECK_MESSAGE(pl->position.y > 0.30f, "light crushed: y=", pl->position.y);
}

TEST_CASE("jolt: fast sphere does not tunnel through wall") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, 0.0f, 0.0f});
    Box wall_shape{Vec3{0.2f, 5.0f, 5.0f}};
    RigidBody wall; wall.type = BodyType::kStatic; wall.position = {0, 0, 0};
    wall.inv_mass = 0.0f; wall.set_shape(&wall_shape);
    world->create_body(wall);

    Sphere sphere_shape{0.5f};
    RigidBody b = dyn_at({-5.0f, 0.0f, 0.0f});
    b.linear_velocity = {200.0f, 0.0f, 0.0f};
    b.ccd_enabled = true;
    b.set_shape(&sphere_shape);
    u32 id = world->create_body(b);
    for (int i = 0; i < 120; ++i) world->step(kDt);

    auto* s = world->get_body(id);
    REQUIRE(s != nullptr);
    CHECK_MESSAGE(s->position.x < 0.8f, "sphere tunneled: x=", s->position.x);
}

TEST_CASE("jolt: raycast hits a body") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, 0.0f, 0.0f});
    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody b = dyn_at({0.0f, 0.0f, 0.0f}); b.set_shape(&box_shape);
    u32 id = world->create_body(b);
    world->step(kDt);  // build broadphase

    RaycastHit hit = world->raycast({0.0f, 5.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, 10.0f);
    CHECK_MESSAGE(hit.hit, "ray missed the box");
    CHECK_MESSAGE(hit.distance == doctest::Approx(4.5f).epsilon(0.05f), "wrong hit distance: ", hit.distance);
    CHECK(hit.body_id == id);
}

TEST_CASE("jolt: contact events report body pairs that start touching") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});
    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground; ground.type = BodyType::kStatic; ground.position = {0, -0.5f, 0};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    const u32 gid = world->create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody b = dyn_at({0.0f, 3.0f, 0.0f}); b.set_shape(&box_shape);
    const u32 bid = world->create_body(b);

    bool saw_pair = false;
    int total = 0;
    for (int i = 0; i < 240; ++i) {
        world->step(kDt);
        for (const auto& c : world->drain_contacts()) {
            ++total;
            if ((c.body_a == bid && c.body_b == gid) || (c.body_a == gid && c.body_b == bid)) {
                saw_pair = true;
            }
        }
    }
    CHECK_MESSAGE(saw_pair, "no contact event for the box landing on the ground");
    CHECK_MESSAGE(world->drain_contacts().empty(), "drain should have cleared the buffer");
    (void)total;
}

TEST_CASE("jolt: compute_energy is finite and positive") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});
    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody b = dyn_at({0.0f, 5.0f, 0.0f}); b.set_shape(&box_shape);
    world->create_body(b);
    f32 e = world->compute_energy();
    CHECK(std::isfinite(e));
    CHECK(e > 0.0f);
}

TEST_CASE("jolt: capsule settles on ground") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});
    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground; ground.type = BodyType::kStatic; ground.position = {0, -0.5f, 0};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    world->create_body(ground);

    Capsule cap_shape{0.3f, 0.5f};  // radius, half-height
    RigidBody b = dyn_at({0.0f, 3.0f, 0.0f}); b.set_shape(&cap_shape);
    u32 id = world->create_body(b);
    for (int i = 0; i < 400; ++i) world->step(kDt);

    auto* p = world->get_body(id);
    REQUIRE(p != nullptr);
    CHECK_MESSAGE(p->position.y > 0.2f, "capsule sank/tunneled: y=", p->position.y);
    CHECK_MESSAGE(speed(p) < 0.15f, "capsule not settled: |v|=", speed(p));
}

// ── Body control ────────────────────────────────────────────────────────────

TEST_CASE("jolt: apply_impulse changes velocity") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, 0.0f, 0.0f});
    Sphere s{0.5f};
    RigidBody b = dyn_at({0.0f, 0.0f, 0.0f}); b.set_shape(&s);
    u32 id = world->create_body(b);
    world->apply_impulse(id, {5.0f, 0.0f, 0.0f});  // mass 1 -> dv = 5
    world->step(kDt);
    auto* p = world->get_body(id);
    REQUIRE(p != nullptr);
    CHECK(p->linear_velocity.x == doctest::Approx(5.0f).epsilon(0.05f));
    CHECK(p->position.x > 0.0f);
}

TEST_CASE("jolt: set_linear_velocity and set_transform") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, 0.0f, 0.0f});
    Sphere s{0.5f};
    RigidBody b = dyn_at({0.0f, 0.0f, 0.0f}); b.set_shape(&s);
    u32 id = world->create_body(b);

    world->set_transform(id, {10.0f, 2.0f, 0.0f}, okn::math::Quat{0, 0, 0, 1});
    auto* p = world->get_body(id);
    REQUIRE(p != nullptr);
    CHECK(p->position.x == doctest::Approx(10.0f));  // immediate (mirror updated)

    world->set_linear_velocity(id, {0.0f, 0.0f, 4.0f});
    world->step(kDt);
    p = world->get_body(id);
    CHECK(p->linear_velocity.z == doctest::Approx(4.0f).epsilon(0.05f));
    CHECK(p->position.z > 0.0f);
}

// ── Joints ──────────────────────────────────────────────────────────────────

TEST_CASE("jolt: distance joint holds a pendulum at fixed radius") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});
    Sphere s{0.3f};
    RigidBody anchor; anchor.type = BodyType::kStatic; anchor.position = {0, 5, 0};
    anchor.inv_mass = 0.0f; anchor.set_shape(&s);
    RigidBody ball = dyn_at({2.0f, 5.0f, 0.0f}); ball.set_shape(&s);
    u32 ia = world->create_body(anchor);
    u32 ib = world->create_body(ball);
    JointDesc jd; jd.body_a = ia; jd.body_b = ib; jd.type = JointType::kDistance;
    world->create_joint(jd);

    for (int i = 0; i < 300; ++i) world->step(kDt);
    auto* a = world->get_body(ia); auto* b = world->get_body(ib);
    REQUIRE(a != nullptr); REQUIRE(b != nullptr);
    f32 dist = Vec3::distance(a->position, b->position);
    CHECK_MESSAGE(std::abs(dist - 2.0f) < 0.15f, "distance joint stretched: dist=", dist);
    CHECK_MESSAGE(b->position.y < a->position.y, "pendulum did not swing down");
}

TEST_CASE("jolt: fixed joint moves bodies as one rigid unit") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, 0.0f, 0.0f});
    Sphere s{0.3f};
    RigidBody a = dyn_at({0.0f, 0.0f, 0.0f}); a.set_shape(&s);
    RigidBody b = dyn_at({1.0f, 0.0f, 0.0f}); b.set_shape(&s);
    u32 ia = world->create_body(a);
    u32 ib = world->create_body(b);
    JointDesc jd; jd.body_a = ia; jd.body_b = ib; jd.type = JointType::kFixed;
    world->create_joint(jd);

    world->apply_impulse(ib, {0.0f, 5.0f, 0.0f});  // kick only B
    for (int i = 0; i < 120; ++i) world->step(kDt);
    auto* pa = world->get_body(ia); auto* pb = world->get_body(ib);
    REQUIRE(pa != nullptr); REQUIRE(pb != nullptr);
    f32 dist = Vec3::distance(pa->position, pb->position);
    CHECK_MESSAGE(std::abs(dist - 1.0f) < 0.15f, "fixed joint offset drifted: dist=", dist);
    CHECK_MESSAGE(pa->position.y > 0.5f, "body A not dragged along by B: y=", pa->position.y);
}

TEST_CASE("jolt: hinge joint swings about its axis and stays attached") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});
    Sphere arm{0.1f};  // small + spaced so anchor and door don't collide
    RigidBody anchor; anchor.type = BodyType::kStatic; anchor.position = {0, 5, 0};
    anchor.inv_mass = 0.0f; anchor.set_shape(&arm);
    RigidBody door = dyn_at({1.0f, 5.0f, 0.0f}); door.set_shape(&arm);
    u32 ia = world->create_body(anchor);
    u32 ib = world->create_body(door);
    JointDesc jd; jd.body_a = ia; jd.body_b = ib; jd.type = JointType::kHinge;
    jd.anchor = {0, 5, 0}; jd.axis = {0, 0, 1};  // hinge about Z at the anchor
    world->create_joint(jd);

    for (int i = 0; i < 300; ++i) world->step(kDt);
    auto* d = world->get_body(ib);
    REQUIRE(d != nullptr);
    f32 dist = Vec3::distance(d->position, {0, 5, 0});
    CHECK_MESSAGE(std::abs(dist - 1.0f) < 0.2f, "hinge detached: dist from pivot=", dist);
    CHECK_MESSAGE(d->position.y < 4.9f, "hinge door did not swing down: y=", d->position.y);
    CHECK_MESSAGE(std::abs(d->position.z) < 0.1f, "hinge drifted off its plane: z=", d->position.z);
}

// ── Mesh shape ────────────────────────────────────────────────────────────────

TEST_CASE("jolt: sphere rests on a static triangle-mesh ground") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});

    // Flat quad in the y=0 plane, two triangles wound CCW for +Y face normals.
    std::vector<Vec3> verts = {
        {-5.0f, 0.0f, -5.0f}, {5.0f, 0.0f, -5.0f}, {5.0f, 0.0f, 5.0f}, {-5.0f, 0.0f, 5.0f}};
    std::vector<u32> tris = {0, 2, 1, 0, 3, 2};
    Mesh ground_mesh{verts, tris};
    RigidBody ground; ground.type = BodyType::kStatic; ground.position = {0, 0, 0};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_mesh);
    world->create_body(ground);

    Sphere s{0.5f};
    RigidBody b = dyn_at({0.0f, 3.0f, 0.0f}); b.set_shape(&s);
    u32 id = world->create_body(b);
    for (int i = 0; i < 300; ++i) world->step(kDt);

    auto* p = world->get_body(id);
    REQUIRE(p != nullptr);
    CHECK_MESSAGE(p->position.y > 0.40f, "sphere fell through mesh: y=", p->position.y);
    CHECK_MESSAGE(p->position.y < 0.70f, "sphere floating above mesh: y=", p->position.y);
    CHECK_MESSAGE(speed(p) < 0.15f, "sphere not settled on mesh: |v|=", speed(p));
}

TEST_CASE("jolt: joint disable_collision lets overlapping bodies swing") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});
    Box arm{Vec3{0.5f, 0.1f, 0.1f}};
    RigidBody anchor; anchor.type = BodyType::kStatic; anchor.position = {0, 5, 0};
    anchor.inv_mass = 0.0f; anchor.set_shape(&arm);
    RigidBody door = dyn_at({1.0f, 5.0f, 0.0f}); door.set_shape(&arm);  // boxes touch at x=0.5
    u32 ia = world->create_body(anchor);
    u32 ib = world->create_body(door);
    JointDesc jd; jd.body_a = ia; jd.body_b = ib; jd.type = JointType::kHinge;
    jd.anchor = {0, 5, 0}; jd.axis = {0, 0, 1};
    jd.disable_collision = true;  // without this the boxes collide and the door cannot swing
    world->create_joint(jd);

    for (int i = 0; i < 300; ++i) world->step(kDt);
    auto* d = world->get_body(ib);
    REQUIRE(d != nullptr);
    CHECK_MESSAGE(d->position.y < 4.7f, "door did not swing (collision not disabled): y=", d->position.y);
}

TEST_CASE("jolt: character falls, lands grounded, and walks on the floor") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -20.0f, 0.0f});
    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground; ground.type = BodyType::kStatic; ground.position = {0, -0.5f, 0};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    world->create_body(ground);

    CharacterDesc cd;
    cd.position = {0.0f, 3.0f, 0.0f};
    cd.radius = 0.3f;
    cd.half_height = 0.5f;
    const u32 cid = world->create_character(cd);

    // Fall under our own gravity until grounded (the caller owns velocity).
    f32 vy = 0.0f;
    bool grounded = false;
    for (int i = 0; i < 200 && !grounded; ++i) {
        vy -= 20.0f * kDt;
        world->character_move(cid, {0.0f, vy, 0.0f}, kDt);
        if (world->character_is_grounded(cid)) { grounded = true; }
    }
    REQUIRE(grounded);
    const Vec3 landed = world->character_position(cid);
    // Capsule (half_height 0.5 + radius 0.3) rests with its center ~0.8 above y=0.
    CHECK_MESSAGE(landed.y > 0.6f, "character sank: y=", landed.y);
    CHECK_MESSAGE(landed.y < 1.0f, "character floating: y=", landed.y);

    // Walk +x along the floor (small downward keeps it stuck); stays grounded.
    const f32 x0 = world->character_position(cid).x;
    for (int i = 0; i < 90; ++i) {
        world->character_move(cid, {3.0f, -2.0f, 0.0f}, kDt);
    }
    const Vec3 after = world->character_position(cid);
    CHECK_MESSAGE(after.x > x0 + 1.0f, "character did not walk: x=", after.x);
    CHECK(world->character_is_grounded(cid));
    const bool on_floor = (after.y > 0.6f) && (after.y < 1.0f);
    CHECK_MESSAGE(on_floor, "character left the floor: y=", after.y);

    world->destroy_character(cid);
}

TEST_CASE("jolt: box-shaped character lands flat and rests on a narrow ledge") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -20.0f, 0.0f});
    // A narrow ledge spanning x[-1,1], top at y=0.
    Box ledge_shape{Vec3{1.0f, 0.5f, 1.0f}};
    RigidBody ledge; ledge.type = BodyType::kStatic; ledge.position = {0, -0.5f, 0};
    ledge.inv_mass = 0.0f; ledge.set_shape(&ledge_shape);
    world->create_body(ledge);

    CharacterDesc cd;
    cd.position = {0.5f, 2.0f, 0.0f};            // drop near the right edge
    cd.radius = 0.4f;                            // box half-width
    cd.half_height = 0.1f;                       // box {0.4, 0.5, 0.4}, total half-height 0.5
    cd.shape = CharacterShape::Box;
    const u32 cid = world->create_character(cd);

    f32 vy = 0.0f;
    bool grounded = false;
    for (int i = 0; i < 200 && !grounded; ++i) {
        vy -= 20.0f * kDt;
        world->character_move(cid, {0.0f, vy, 0.0f}, kDt);
        if (world->character_is_grounded(cid)) { grounded = true; }
    }
    REQUIRE(grounded);
    const Vec3 landed = world->character_position(cid);
    // Box half-height 0.5 rests with its center ~0.5 above the ledge top (y=0).
    CHECK_MESSAGE(landed.y > 0.3f, "box sank: y=", landed.y);
    CHECK_MESSAGE(landed.y < 0.7f, "box floating: y=", landed.y);

    // Rest in place (gentle gravity, no horizontal push): the flat bottom holds the
    // ledge — it neither sinks nor drifts off the edge.
    for (int i = 0; i < 120; ++i) {
        if (world->character_is_grounded(cid)) { vy = 0.0f; }
        vy -= 20.0f * kDt;
        world->character_move(cid, {0.0f, vy, 0.0f}, kDt);
    }
    const Vec3 rest = world->character_position(cid);
    CHECK(world->character_is_grounded(cid));
    const f32 dx = rest.x - landed.x;
    const bool stayed = (dx < 0.2f) && (dx > -0.2f) && (rest.y > 0.3f);
    CHECK_MESSAGE(stayed, "box did not rest stably: x=", rest.x, " y=", rest.y);

    world->destroy_character(cid);
}

TEST_CASE("jolt: character auto-climbs a low step") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -20.0f, 0.0f});
    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground; ground.type = BodyType::kStatic; ground.position = {0, -0.5f, 0};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    world->create_body(ground);

    // A 0.25-tall step (top at y=0.25) spanning x in [3,7], in the walk path.
    Box step_shape{Vec3{2.0f, 0.125f, 5.0f}};
    RigidBody step; step.type = BodyType::kStatic; step.position = {5.0f, 0.125f, 0.0f};
    step.inv_mass = 0.0f; step.set_shape(&step_shape);
    world->create_body(step);

    CharacterDesc cd;
    cd.position = {0.0f, 3.0f, 0.0f};
    cd.radius = 0.3f; cd.half_height = 0.5f; cd.step_height = 0.4f;
    const u32 cid = world->create_character(cd);

    f32 vy = 0.0f;
    for (int i = 0; i < 200; ++i) {
        vy -= 20.0f * kDt;
        world->character_move(cid, {0.0f, vy, 0.0f}, kDt);
        if (world->character_is_grounded(cid)) { break; }
    }
    const f32 floor_y = world->character_position(cid).y;

    // Walk into the step; the controller should auto-climb it (no jump). Gentle
    // gravity (zeroed while grounded) so the downward velocity can't fight the
    // step-up. Stop once on top of the step (x>4) so we don't walk off the far end.
    f32 wy = 0.0f;
    for (int i = 0; i < 240; ++i) {
        if (world->character_is_grounded(cid)) { wy = 0.0f; }
        wy -= 20.0f * kDt;
        world->character_move(cid, {3.0f, wy, 0.0f}, kDt);
        if (world->character_position(cid).x > 4.0f) { break; }
    }
    const Vec3 atop = world->character_position(cid);
    CHECK_MESSAGE(atop.x > 3.0f, "did not reach the step: x=", atop.x);
    CHECK_MESSAGE(atop.y > floor_y + 0.1f, "did not climb the step: y=", atop.y);

    world->destroy_character(cid);
}

TEST_CASE("jolt: collision masks decide which bodies collide") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, 0.0f, 0.0f});   // no gravity — isolate the layer filter
    Box bs{Vec3{0.5f, 0.5f, 0.5f}};

    // Pair 1: overlapping, masks exclude each other -> pass through (stay overlapping).
    RigidBody a = dyn_at({0.0f, 0.0f, 0.0f}); a.set_shape(&bs);
    a.collision_group = 1; a.collision_mask = 0;             // collides with nothing
    RigidBody b = dyn_at({0.2f, 0.0f, 0.0f}); b.set_shape(&bs);
    b.collision_group = 2; b.collision_mask = 0xFFFFFFFF;
    const u32 ida = world->create_body(a);
    const u32 idb = world->create_body(b);

    // Pair 2: same overlap, both default (collide with everything) -> push apart.
    RigidBody c = dyn_at({10.0f, 0.0f, 0.0f}); c.set_shape(&bs);
    RigidBody d = dyn_at({10.2f, 0.0f, 0.0f}); d.set_shape(&bs);
    const u32 idc = world->create_body(c);
    const u32 idd = world->create_body(d);

    // Pair 3: an OUT-OF-RANGE group (>=32) must still honor its mask, not fail open. e
    // has group 40 (clamped to 31 + a warning) and mask 0, so it excludes itself from f.
    RigidBody e = dyn_at({-10.0f, 0.0f, 0.0f}); e.set_shape(&bs);
    e.collision_group = 40; e.collision_mask = 0;
    RigidBody f = dyn_at({-9.8f, 0.0f, 0.0f}); f.set_shape(&bs);
    const u32 ide = world->create_body(e);
    const u32 idf = world->create_body(f);

    for (int i = 0; i < 90; ++i) { world->step(kDt); }

    const f32 sep_masked  = std::fabs(world->get_body(ida)->position.x - world->get_body(idb)->position.x);
    const f32 sep_collide = std::fabs(world->get_body(idc)->position.x - world->get_body(idd)->position.x);
    const f32 sep_oor     = std::fabs(world->get_body(ide)->position.x - world->get_body(idf)->position.x);
    CHECK_MESSAGE(sep_masked < 0.4f,  "masked-out bodies should pass through: sep=", sep_masked);
    CHECK_MESSAGE(sep_collide > 0.6f, "default bodies should push apart: sep=", sep_collide);
    CHECK_MESSAGE(sep_oor    < 0.4f,  "out-of-range group must still honor mask=0: sep=", sep_oor);
}

TEST_CASE("jolt: a sensor volume fires enter/stay/exit and exerts no force") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -20.0f, 0.0f});

    // Static sensor slab at y=0 the faller drops straight through.
    Box sensor_shape{Vec3{2.0f, 0.5f, 2.0f}};
    RigidBody sensor; sensor.type = BodyType::kStatic; sensor.position = {0, 0, 0};
    sensor.inv_mass = 0.0f; sensor.set_shape(&sensor_shape); sensor.is_sensor = true;
    const u32 sid = world->create_body(sensor);

    Box ball_shape{Vec3{0.3f, 0.3f, 0.3f}};
    RigidBody ball = dyn_at({0.0f, 4.0f, 0.0f}); ball.set_shape(&ball_shape);
    const u32 bid = world->create_body(ball);

    int enter = 0, stay = 0, exit = 0;
    for (int i = 0; i < 200; ++i) {
        world->step(kDt);
        for (const auto& e : world->drain_contacts()) {
            const bool pair = (e.body_a == sid && e.body_b == bid) || (e.body_a == bid && e.body_b == sid);
            if (!pair) { continue; }
            if (e.phase == ContactPhase::Enter) { ++enter; }
            else if (e.phase == ContactPhase::Stay) { ++stay; }
            else { ++exit; }
        }
    }
    const f32 final_y = world->get_body(bid)->position.y;
    CHECK_MESSAGE(enter >= 1, "sensor never fired Enter");
    CHECK_MESSAGE(stay  >= 1, "sensor never fired Stay");
    CHECK_MESSAGE(exit  >= 1, "sensor never fired Exit");
    // No collision response: the ball fell straight through to well below the sensor.
    CHECK_MESSAGE(final_y < -3.0f, "sensor stopped the faller (should pass through): y=", final_y);
}

TEST_CASE("jolt: non-sensor contacts report Enter only (collision consumers aren't flooded)") {
    // Locks the backward-compat guarantee that protects knockdown (thump on any event)
    // and mario (per-event stomp/hurt): a resting box stays in persistent contact, but
    // because neither body is a sensor it must NEVER emit Stay/Exit — only Enter.
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -20.0f, 0.0f});
    Box ground_shape{Vec3{10.0f, 0.5f, 10.0f}};
    RigidBody ground; ground.type = BodyType::kStatic; ground.position = {0, -0.5f, 0};
    ground.inv_mass = 0.0f; ground.set_shape(&ground_shape);
    const u32 gid = world->create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    RigidBody b = dyn_at({0.0f, 1.5f, 0.0f}); b.set_shape(&box_shape);
    const u32 bid = world->create_body(b);

    int enter = 0, stay = 0, exit = 0;
    for (int i = 0; i < 240; ++i) {   // fall, land, then rest in a persistent contact
        world->step(kDt);
        for (const auto& e : world->drain_contacts()) {
            const bool pair = (e.body_a == gid && e.body_b == bid) || (e.body_a == bid && e.body_b == gid);
            if (!pair) { continue; }
            if (e.phase == ContactPhase::Enter) { ++enter; }
            else if (e.phase == ContactPhase::Stay) { ++stay; }
            else { ++exit; }
        }
    }
    CHECK_MESSAGE(enter >= 1, "began-touching Enter never fired for the resting box");
    CHECK_MESSAGE(stay == 0, "non-sensor contact leaked Stay (would flood collision consumers): n=", stay);
    CHECK_MESSAGE(exit == 0, "non-sensor contact leaked Exit: n=", exit);
}

TEST_CASE("jolt: a masked-out body does not trigger a sensor") {
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -20.0f, 0.0f});

    Box sensor_shape{Vec3{2.0f, 0.5f, 2.0f}};
    RigidBody sensor; sensor.type = BodyType::kStatic; sensor.position = {0, 0, 0};
    sensor.inv_mass = 0.0f; sensor.set_shape(&sensor_shape); sensor.is_sensor = true;
    sensor.collision_group = 1; sensor.collision_mask = (1u << 3);   // detects only group 3
    const u32 sid = world->create_body(sensor);

    Box ball_shape{Vec3{0.3f, 0.3f, 0.3f}};
    RigidBody ball = dyn_at({0.0f, 4.0f, 0.0f}); ball.set_shape(&ball_shape);
    ball.collision_group = 2; ball.collision_mask = 0xFFFFFFFF;      // group 2 — not detected
    const u32 bid = world->create_body(ball);

    int events = 0;
    for (int i = 0; i < 200; ++i) {
        world->step(kDt);
        for (const auto& e : world->drain_contacts()) {
            if ((e.body_a == sid && e.body_b == bid) || (e.body_a == bid && e.body_b == sid)) { ++events; }
        }
    }
    CHECK_MESSAGE(events == 0, "sensor fired for a masked-out body: n=", events);
}

TEST_CASE("jolt: TriggerSet routes a kinematic proxy's enter/stay/exit (the player-trigger pattern)") {
    // The reusable game pattern trigger_volume.hpp documents: a goal/checkpoint sensor
    // (group 2, detects only group 1) + a kinematic player-proxy (group 1, meets only
    // group 2 — invisible to the rest of gameplay), teleported to the character each
    // frame. Also the suite's first kinematic-vs-sensor coverage.
    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -20.0f, 0.0f});

    TriggerSet triggers(*world);
    int enter = 0, stay = 0, exit = 0;
    const u32 tid = triggers.add_box({0, 0, 0}, {1.0f, 1.0f, 1.0f},
        {.on_enter = [&](u32, u32) { ++enter; },
         .on_stay  = [&](u32, u32) { ++stay; },
         .on_exit  = [&](u32, u32) { ++exit; }},
        /*group=*/2, /*mask=*/(1u << 1));
    CHECK_EQ(triggers.size(), 1u);

    Box proxy_shape{Vec3{0.4f, 0.5f, 0.4f}};
    RigidBody proxy; proxy.type = BodyType::kKinematic; proxy.position = {6.0f, 0.0f, 0.0f};
    proxy.set_shape(&proxy_shape);
    proxy.collision_group = 1; proxy.collision_mask = (1u << 2);
    proxy.allow_sleep = false;   // stay trigger-tracked while parked inside
    const u32 pid = world->create_body(proxy);
    CHECK_NE(pid, tid);

    const auto pump = [&](int steps) {
        for (int i = 0; i < steps; ++i) {
            world->step(kDt);
            triggers.dispatch(world->drain_contacts());
        }
    };

    pump(5);   // far away: nothing fires
    CHECK_EQ(enter + stay + exit, 0);

    world->set_transform(pid, {0.0f, 0.0f, 0.0f}, okn::math::Quat{0, 0, 0, 1});   // teleport IN
    pump(8);
    CHECK_MESSAGE(enter >= 1, "kinematic proxy entering the trigger never fired on_enter");
    CHECK_MESSAGE(stay >= 1, "parked proxy never fired on_stay");
    CHECK_MESSAGE(exit == 0, "on_exit fired while still inside: n=", exit);

    world->set_transform(pid, {6.0f, 0.0f, 0.0f}, okn::math::Quat{0, 0, 0, 1});   // teleport OUT
    pump(8);
    CHECK_MESSAGE(exit >= 1, "proxy leaving the trigger never fired on_exit");
}
