#include <doctest/doctest.h>
#include <okn/physics/detection/raycast.hpp>
#include <okn/physics/world.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/physics/shapes/capsule.hpp>
#include <okn/physics/shapes/cylinder.hpp>
#include <cmath>

using namespace okn::physics;
using okn::math::Vec3;
using okn::math::f32;

TEST_CASE("raycast_sphere - direct hit") {
    auto hit = raycast_sphere({0,5,0}, {0,-1,0}, {0,0,0}, 1.0f);
    CHECK(hit.hit);
    CHECK(hit.distance == doctest::Approx(4.0f).epsilon(0.01f));
    CHECK(hit.point.y == doctest::Approx(1.0f).epsilon(0.01f));
    CHECK(hit.normal.y == doctest::Approx(1.0f).epsilon(0.01f));
}

TEST_CASE("raycast_sphere - miss") {
    auto hit = raycast_sphere({0,5,0}, {0,-1,0}, {10,0,0}, 1.0f);
    CHECK_FALSE(hit.hit);
}

TEST_CASE("raycast_sphere - inside") {
    auto hit = raycast_sphere({0,0,0}, {1,0,0}, {0,0,0}, 2.0f);
    CHECK(hit.hit);
    CHECK(hit.distance == doctest::Approx(2.0f).epsilon(0.01f));
}

TEST_CASE("raycast_aabb - direct hit") {
    auto hit = raycast_aabb({0,5,0}, {0,-1,0}, {-1,-1,-1}, {1,1,1});
    CHECK(hit.hit);
    CHECK(hit.point.y == doctest::Approx(1.0f).epsilon(0.01f));
    CHECK(hit.normal.y == doctest::Approx(1.0f).epsilon(0.01f));
}

TEST_CASE("raycast_aabb - miss") {
    auto hit = raycast_aabb({0,5,0}, {0,-1,0}, {10,10,10}, {11,11,11});
    CHECK_FALSE(hit.hit);
}

TEST_CASE("raycast_aabb - from inside") {
    auto hit = raycast_aabb({0,0,0}, {1,0,0}, {-2,-2,-2}, {2,2,2});
    CHECK(hit.hit);
    // Origin inside: distance is 0 (immediate hit at origin)
    CHECK(hit.distance == doctest::Approx(0.0f).epsilon(0.01f));
}

TEST_CASE("raycast_box - no rotation") {
    auto hit = raycast_box({0,5,0}, {0,-1,0}, {0,0,0}, {1,1,1}, 0,0,0,1);
    CHECK(hit.hit);
    CHECK(hit.point.y == doctest::Approx(1.0f).epsilon(0.01f));
}

TEST_CASE("raycast_box - with rotation") {
    // Box rotated 45 deg around Z, centered at origin
    f32 a=45.0f*3.14159f/180.0f;
    f32 qz=std::sin(a*0.5f), qw=std::cos(a*0.5f);
    auto hit = raycast_box({0,5,0}, {0,-1,0}, {0,0,0}, {1,0.5f,1}, 0,0,qz,qw);
    CHECK(hit.hit);
}

TEST_CASE("raycast_capsule - body hit") {
    auto hit = raycast_capsule({2,0,0}, {-1,0,0}, {0,0,0}, 0.5f, 1.0f);
    CHECK(hit.hit);
}

TEST_CASE("raycast_capsule - endcap hit") {
    auto hit = raycast_capsule({0,3,0}, {0,-1,0}, {0,0,0}, 0.5f, 1.0f);
    CHECK(hit.hit);
}

TEST_CASE("raycast_capsule - miss") {
    auto hit = raycast_capsule({0,5,0}, {0,-1,0}, {10,0,0}, 0.5f, 1.0f);
    CHECK_FALSE(hit.hit);
}

TEST_CASE("raycast_cylinder - body hit") {
    auto hit = raycast_cylinder({2,0,0}, {-1,0,0}, {0,0,0}, 0.5f, 1.0f);
    CHECK(hit.hit);
}

TEST_CASE("raycast_cylinder - cap hit") {
    auto hit = raycast_cylinder({0,3,0}, {0,-1,0}, {0,0,0}, 0.5f, 1.0f);
    CHECK(hit.hit);
    CHECK(hit.normal.y == doctest::Approx(1.0f).epsilon(0.01f));
}

TEST_CASE("raycast_cylinder - miss") {
    auto hit = raycast_cylinder({0,5,0}, {0,-1,0}, {10,0,0}, 0.5f, 1.0f);
    CHECK_FALSE(hit.hit);
}

TEST_CASE("PhysicsWorld::raycast - sphere body") {
    PhysicsWorld world;
    Sphere shape(0.5f);
    RigidBody body;
    body.position = {0,0,0};
    body.set_shape(&shape);
    world.create_body(body);
    auto hit = world.raycast({0,5,0}, {0,-1,0});
    CHECK(hit.hit);
    CHECK(hit.body_id == 0); // first body gets id 0
}

TEST_CASE("PhysicsWorld::raycast - box body") {
    PhysicsWorld world;
    Box shape({1,1,1});
    RigidBody body;
    body.position = {0,0,0};
    body.set_shape(&shape);
    world.create_body(body);
    auto hit = world.raycast({0,5,0}, {0,-1,0});
    CHECK(hit.hit);
}

TEST_CASE("PhysicsWorld::raycast - capsule body") {
    PhysicsWorld world;
    Capsule shape(0.5f, 1.0f);
    RigidBody body;
    body.position = {0,0,0};
    body.set_shape(&shape);
    world.create_body(body);
    auto hit = world.raycast({0,5,0}, {0,-1,0});
    CHECK(hit.hit);
}

TEST_CASE("PhysicsWorld::raycast - closest hit") {
    PhysicsWorld world;
    Sphere s1(0.5f);
    RigidBody b1; b1.position={0,0,0}; b1.set_shape(&s1); world.create_body(b1);
    Sphere s2(0.5f);
    RigidBody b2; b2.position={0,3,0}; b2.set_shape(&s2); world.create_body(b2);
    auto hit = world.raycast({0,5,0}, {0,-1,0});
    CHECK(hit.hit);
    // Should hit b2 (closer) not b1
    CHECK(hit.point.y == doctest::Approx(3.5f).epsilon(0.1f));
}
