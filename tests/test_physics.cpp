#include <doctest/doctest.h>
#include <okn/physics/world.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/dynamics/integrator.hpp>
#include <okn/physics/dynamics/sleep.hpp>
#include <okn/physics/solver/solver_pgs.hpp>
#include <okn/physics/solver/solver_registry.hpp>
#include <cmath>

using namespace okn::physics;

TEST_CASE("okn::physics::RigidBody - creation") {
    RigidBody body;
    CHECK(body.position == Vec3::zero());
    CHECK(body.mass == doctest::Approx(1.0f));
    CHECK(body.inv_mass == doctest::Approx(1.0f));
    CHECK(body.type == BodyType::kDynamic);
    CHECK(!body.asleep);
}

TEST_CASE("okn::physics::RigidBody - integrate") {
    RigidBody body;
    body.position = Vec3{0.0f, 10.0f, 0.0f};
    body.mass = 1.0f;
    body.inv_mass = 1.0f;
    body.apply_force(Vec3{0.0f, -9.81f, 0.0f}, Vec3::zero());
    body.integrate(0.016f);
    CHECK(body.position.y < 10.0f);
    CHECK(body.linear_velocity.length_sq() > 0.0f);
}

TEST_CASE("okn::physics::RigidBody - apply_force") {
    RigidBody body;
    body.mass = 1.0f;
    body.inv_mass = 1.0f;
    body.apply_force(Vec3{10.0f, 0.0f, 0.0f}, Vec3::zero());
    CHECK(body.force_accumulator.x == doctest::Approx(10.0f));
    CHECK(body.force_accumulator.y == doctest::Approx(0.0f));
}

TEST_CASE("okn::physics::RigidBody - apply_impulse") {
    RigidBody body;
    body.mass = 1.0f;
    body.inv_mass = 1.0f;
    body.apply_impulse(Vec3{5.0f, 0.0f, 0.0f}, Vec3::zero());
    CHECK(body.linear_velocity.x == doctest::Approx(5.0f));
}

TEST_CASE("okn::physics::RigidBody - static no integrate") {
    RigidBody body;
    body.type = BodyType::kStatic;
    body.position = Vec3{0.0f, 10.0f, 0.0f};
    body.apply_force(Vec3{0.0f, -9.81f, 0.0f}, Vec3::zero());
    body.integrate(0.016f);
    CHECK(body.position.y == doctest::Approx(10.0f));
}

TEST_CASE("okn::physics::clear_forces") {
    RigidBody body;
    body.apply_force(Vec3{1.0f, 2.0f, 3.0f}, Vec3::zero());
    clear_forces(body);
    CHECK(body.force_accumulator == Vec3::zero());
    CHECK(body.torque_accumulator == Vec3::zero());
}

TEST_CASE("okn::physics::SleepManager") {
    RigidBody body;
    SleepManager sm;
    sm.update(body, 0.5f);
    sm.update(body, 0.5f);
    sm.update(body, 0.5f);
    CHECK(body.asleep);
    sm.wake(body);
    CHECK(!body.asleep);
}

TEST_CASE("okn::physics::PgsSolver - basic collision") {
    RigidBody a;
    a.body_id = 0;
    a.position = Vec3{0.0f, 1.0f, 0.0f};
    a.mass = 1.0f;
    a.inv_mass = 1.0f;
    a.linear_velocity = Vec3{0.0f, -1.0f, 0.0f};

    RigidBody b;
    b.body_id = 1;
    b.type = BodyType::kStatic;
    b.position = Vec3{0.0f, 0.0f, 0.0f};
    b.mass = 0.0f;
    b.inv_mass = 0.0f;

    ContactManifold m;
    m.body_a = 0;
    m.body_b = 1;
    ContactPoint cp;
    cp.position = Vec3{0.0f, 0.5f, 0.0f};
    cp.normal = Vec3{0.0f, -1.0f, 0.0f};
    cp.penetration = 0.1f;
    m.points.push_back(cp);

    std::vector<RigidBody*> island = {&a, &b};
    std::vector<ContactManifold> contacts = {m};

    PgsSolver solver;
    solver.solve(island, contacts, 0.016f);
    CHECK(a.linear_velocity.y > -1.0f);
}

TEST_CASE("okn::physics::PhysicsWorld - create and destroy") {
    PhysicsWorld world;
    RigidBody desc;
    u32 id = world.create_body(desc);
    CHECK(id == 0);
    CHECK(world.body_count() == 1);
    auto* body = world.get_body(id);
    CHECK(body != nullptr);
    world.destroy_body(id);
    CHECK(world.body_count() == 0);
}

TEST_CASE("okn::physics::PhysicsWorld - step") {
    PhysicsWorld world;
    world.set_gravity(Vec3{0.0f, -10.0f, 0.0f});

    RigidBody ground;
    ground.type = BodyType::kStatic;
    ground.position = Vec3{0.0f, 0.0f, 0.0f};
    world.create_body(ground);

    RigidBody box;
    box.position = Vec3{0.0f, 5.0f, 0.0f};
    box.mass = 1.0f;
    box.inv_mass = 1.0f;
    world.create_body(box);

    world.step(0.016f);
    auto* box_body = world.get_body(1);
    CHECK(box_body->position.y < 5.0f);
    CHECK(box_body->linear_velocity.y < 0.0f);
}

TEST_CASE("okn::physics::PhysicsWorld - rigid body stacking") {
    PhysicsWorld world;
    world.set_gravity(Vec3{0.0f, -9.81f, 0.0f});

    RigidBody ground;
    ground.type = BodyType::kStatic;
    ground.position = Vec3{0.0f, -1.0f, 0.0f};
    world.create_body(ground);

    RigidBody box1;
    box1.position = Vec3{0.0f, 0.5f, 0.0f};
    box1.mass = 1.0f;
    box1.inv_mass = 1.0f;
    world.create_body(box1);

    RigidBody box2;
    box2.position = Vec3{0.0f, 1.5f, 0.0f};
    box2.mass = 1.0f;
    box2.inv_mass = 1.0f;
    world.create_body(box2);

    for (int i = 0; i < 10; ++i) {
        world.step(0.016f);
    }

    auto* b1 = world.get_body(1);
    auto* b2 = world.get_body(2);
    CHECK(b1->position.y > -2.0f);
    CHECK(b2->position.y >= b1->position.y - 0.1f);
}

TEST_CASE("okn::physics::SolverRegistry - default_pgs") {
    auto solver = SolverRegistry::default_pgs();
    CHECK(solver != nullptr);
}
