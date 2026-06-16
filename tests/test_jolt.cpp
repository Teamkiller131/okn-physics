// Behavioral tests for the Jolt-backed IPhysicsWorld. These run the same scenarios
// as the native golden harness, including the stacking / offset / mass-ratio cases
// the native solver could not hold.

#include <doctest/doctest.h>
#include <okn/physics/impl/physics_factory.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/shapes/capsule.hpp>
#include <cmath>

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
