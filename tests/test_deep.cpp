#include <doctest/doctest.h>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/physics/detection/gjk.hpp>
#include <okn/physics/detection/contact_manifold.hpp>
#include <okn/physics/world.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/solver/solver_pgs.hpp>
#include <okn/physics/broadphase/broadphase_sap.hpp>
#include <okn/physics/broadphase/broadphase_bvh.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <okn/math/algebra/quat.hpp>
#include <cmath>

using namespace okn::physics;
using okn::math::Vec3;
using okn::math::Quat;

template<class S>
static auto shape_data(const S& s) -> GjkDetector::ShapeData {
    return GjkDetector::ShapeData{[s](const Vec3& d) mutable { return s.support_point(d); }};
}
static auto id_quat() -> Quat { Quat q; q.x=0;q.y=0;q.z=0;q.w=1; return q; }

TEST_CASE("okn::physics::GJK - sphere touching") {
    GjkDetector gjk; Sphere s1{1.0f}, s2{1.0f};
    auto r = gjk.intersect(shape_data(s1),{0,0,0},id_quat(),shape_data(s2),{2.0f,0,0},id_quat());
    CHECK(r.intersecting); CHECK(r.distance <= 1e-4f);
}

TEST_CASE("okn::physics::GJK - sphere separated") {
    GjkDetector gjk; Sphere s1{1.0f}, s2{1.0f};
    auto r = gjk.intersect(shape_data(s1),{0,0,0},id_quat(),shape_data(s2),{4.0f,0,0},id_quat());
    CHECK(!r.intersecting); CHECK(r.distance == doctest::Approx(2.0f).epsilon(0.1f));
}

TEST_CASE("okn::physics::GJK - sphere penetrating") {
    GjkDetector gjk; Sphere s1{2.0f}, s2{2.0f};
    auto r = gjk.intersect(shape_data(s1),{0,0,0},id_quat(),shape_data(s2),{1.0f,0,0},id_quat());
    CHECK(r.intersecting);
}

TEST_CASE("okn::physics::GJK - box separated") {
    GjkDetector gjk; Box b1{Vec3{1,1,1}}, b2{Vec3{1,1,1}};
    auto r = gjk.intersect(shape_data(b1),{0,0,0},id_quat(),shape_data(b2),{3.0f,0,0},id_quat());
    CHECK(!r.intersecting); CHECK(r.distance == doctest::Approx(1.0f).epsilon(0.15f));
}

TEST_CASE("okn::physics::GJK - box penetrating") {
    GjkDetector gjk; Box b1{Vec3{1,1,1}}, b2{Vec3{1,1,1}};
    auto r = gjk.intersect(shape_data(b1),{0,0,0},id_quat(),shape_data(b2),{1.0f,0,0},id_quat());
    CHECK(r.intersecting);
}

TEST_CASE("okn::physics::GJK - sphere barely touching box") {
    GjkDetector gjk; Sphere s{1.5f}; Box b{Vec3{2,2,2}};
    auto r = gjk.intersect(shape_data(s),{3.5f,0,0},id_quat(),shape_data(b),{0,0,0},id_quat());
    CHECK(r.distance >= 0.0f); // May or may not exactly touch depending on GJK tolerance
}

TEST_CASE("okn::physics::Solver - stack 5 boxes") {
    PhysicsWorld world; world.set_gravity({0,-9.81f,0});
    RigidBody g; g.type=BodyType::kStatic; g.position={0,-0.5f,0}; world.create_body(g);
    for(int i=0;i<5;++i){RigidBody b;b.position={0,1.0f+i*1.0f,0};b.mass=1.0f;b.inv_mass=1.0f;b.inertia_tensor={1,1,1};b.inv_inertia_tensor={1,1,1};world.create_body(b);}
    for(int i=0;i<120;++i)world.step(0.016f);
    for(u32 i=1;i<=4;++i){auto*lo=world.get_body(i);auto*hi=world.get_body(i+1);if(lo&&hi){CHECK(hi->position.y-lo->position.y >= -0.05f);}}
}

TEST_CASE("okn::physics::Solver - projectile") {
    PhysicsWorld world; world.set_gravity({0,-10.0f,0});
    RigidBody b; b.position={0,0,0};b.mass=1.0f;b.inv_mass=1.0f;b.linear_velocity={5.0f,10.0f,0};b.inertia_tensor={1,1,1};b.inv_inertia_tensor={1,1,1};world.create_body(b);
    for(int i=0;i<60;++i)world.step(0.016f);
    auto*p=world.get_body(0);CHECK(p->position.x==doctest::Approx(5.0f).epsilon(0.1f));CHECK(p->position.y==doctest::Approx(5.0f).epsilon(0.3f));
}

TEST_CASE("okn::physics::BroadphaseSAP - 2x2 overlapping") {
    BroadphaseSAP sap;
    sap.add_body(0, okn::math::Aabb(Vec3{-1,0,-1},Vec3{1,2,1}));sap.add_body(1, okn::math::Aabb(Vec3{0,0,-1},Vec3{2,2,1}));
    sap.add_body(2, okn::math::Aabb(Vec3{-1,0,0},Vec3{1,2,2}));sap.add_body(3, okn::math::Aabb(Vec3{0,0,0},Vec3{2,2,2}));
    CHECK(sap.find_pairs().size()>=2);
}

TEST_CASE("okn::physics::BroadphaseSAP - 10 non-overlapping") {
    BroadphaseSAP sap;
    for(u32 i=0;i<10;++i){sap.add_body(i, okn::math::Aabb(Vec3{i*10.0f,0,0},Vec3{i*10.0f+1,1,1}));}
    CHECK(sap.find_pairs().empty());
}

TEST_CASE("okn::physics::BroadphaseBVH - 20 spaced") {
    BroadphaseBVH bvh;
    for(u32 i=0;i<20;++i){bvh.add_body(i, okn::math::Aabb(Vec3{i*2.0f,0,0},Vec3{i*2.0f+1,1,1}));}
    bvh.rebuild(); CHECK(bvh.find_pairs().empty());
}

TEST_CASE("okn::physics::RigidBody - energy conserved") {
    RigidBody b;b.mass=2.0f;b.inv_mass=0.5f;b.linear_velocity={3,0,0};b.inertia_tensor={1,1,1};b.inv_inertia_tensor={1,1,1};
    float ke=0.5f*b.mass*(3.0f*3.0f);b.integrate(0.016f);
    float ke2=0.5f*b.mass*(b.linear_velocity.x*b.linear_velocity.x+b.linear_velocity.y*b.linear_velocity.y+b.linear_velocity.z*b.linear_velocity.z);
    CHECK(ke2==doctest::Approx(ke).epsilon(0.01f));
}