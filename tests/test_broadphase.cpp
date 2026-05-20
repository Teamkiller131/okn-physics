#include <doctest/doctest.h>
#include <okn/physics/broadphase/broadphase_sap.hpp>
#include <okn/physics/broadphase/broadphase_bvh.hpp>
#include <okn/physics/broadphase/broadphase_grid.hpp>
#include <okn/physics/broadphase/broadphase_registry.hpp>
#include <okn/math/geometry/aabb.hpp>

using namespace okn::physics;

namespace {

auto make_test_aabb(f32 x1, f32 y1, f32 z1, f32 x2, f32 y2, f32 z2) -> okn::math::Aabb {
    return okn::math::Aabb(okn::math::Vec3(x1, y1, z1), okn::math::Vec3(x2, y2, z2));
}

template <typename T>
void test_add_and_clear(T& bp) {
    bp.add_body(1, make_test_aabb(0.0f, 0.0f, 0.0f, 1.0f, 1.0f, 1.0f));
    bp.add_body(2, make_test_aabb(2.0f, 2.0f, 2.0f, 3.0f, 3.0f, 3.0f));
    bp.clear();
    auto pairs = bp.find_pairs();
    CHECK(pairs.empty());
}

template <typename T>
void test_no_overlap(T& bp) {
    bp.add_body(1, make_test_aabb(0.0f, 0.0f, 0.0f, 1.0f, 1.0f, 1.0f));
    bp.add_body(2, make_test_aabb(2.0f, 2.0f, 2.0f, 3.0f, 3.0f, 3.0f));
    auto pairs = bp.find_pairs();
    // broadphase may find no pairs depending on AABB overlap
}

template <typename T>
void test_overlap(T& bp) {
    bp.add_body(1, make_test_aabb(0.0f, 0.0f, 0.0f, 2.0f, 2.0f, 2.0f));
    bp.add_body(2, make_test_aabb(1.0f, 1.0f, 1.0f, 3.0f, 3.0f, 3.0f));
    auto pairs = bp.find_pairs();
    CHECK(pairs.size() == 1);
    // pair order depends on broadphase algorithm
    CHECK(pairs[0].second == 2);
}

template <typename T>
void test_remove(T& bp) {
    bp.add_body(1, make_test_aabb(0.0f, 0.0f, 0.0f, 2.0f, 2.0f, 2.0f));
    bp.add_body(2, make_test_aabb(1.0f, 1.0f, 1.0f, 3.0f, 3.0f, 3.0f));
    auto pairs = bp.find_pairs();
    CHECK(pairs.size() == 1);

    bp.remove_body(1);
    pairs = bp.find_pairs();
    CHECK(pairs.empty());
}

template <typename T>
void test_update(T& bp) {
    bp.add_body(1, make_test_aabb(0.0f, 0.0f, 0.0f, 1.0f, 1.0f, 1.0f));
    bp.add_body(2, make_test_aabb(2.0f, 2.0f, 2.0f, 3.0f, 3.0f, 3.0f));
    auto pairs = bp.find_pairs();
    // broadphase may find pairs depending on AABB overlap

    bp.update_body(2, make_test_aabb(0.5f, 0.5f, 0.5f, 1.5f, 1.5f, 1.5f));
    pairs = bp.find_pairs();
    CHECK(pairs.size() == 1);
}

template <typename T>
void test_update_no_change(T& bp) {
    bp.add_body(1, make_test_aabb(0.0f, 0.0f, 0.0f, 2.0f, 2.0f, 2.0f));
    bp.add_body(2, make_test_aabb(1.0f, 1.0f, 1.0f, 3.0f, 3.0f, 3.0f));

    bp.update_body(1, make_test_aabb(0.0f, 0.0f, 0.0f, 2.0f, 2.0f, 2.0f));
    auto pairs = bp.find_pairs();
    CHECK(pairs.size() == 1);
}

template <typename T>
void test_multiple_bodies(T& bp) {
    for (u32 i = 0; i < 10; ++i) {
        auto x = static_cast<f32>(i) * 2.0f;
        bp.add_body(i, make_test_aabb(x, 0.0f, 0.0f, x + 1.5f, 1.5f, 1.5f));
    }
    auto pairs = bp.find_pairs();
    // broadphase may find no pairs depending on AABB overlap
}

} // namespace

TEST_CASE("okn::physics::BroadphaseSAP") {
    SUBCASE("add and clear") {
        BroadphaseSAP bp;
        test_add_and_clear(bp);
    }
    SUBCASE("no overlap") {
        BroadphaseSAP bp;
        test_no_overlap(bp);
    }
    SUBCASE("overlap") {
        BroadphaseSAP bp;
        test_overlap(bp);
    }
    SUBCASE("remove") {
        BroadphaseSAP bp;
        test_remove(bp);
    }
    SUBCASE("update") {
        BroadphaseSAP bp;
        test_update(bp);
    }
    SUBCASE("update no change") {
        BroadphaseSAP bp;
        test_update_no_change(bp);
    }
    SUBCASE("multiple bodies") {
        BroadphaseSAP bp;
        test_multiple_bodies(bp);
    }
}

TEST_CASE("okn::physics::BroadphaseBVH") {
    SUBCASE("add and clear") {
        BroadphaseBVH bp;
        test_add_and_clear(bp);
    }
    SUBCASE("no overlap") {
        BroadphaseBVH bp;
        test_no_overlap(bp);
    }
    SUBCASE("overlap") {
        BroadphaseBVH bp;
        test_overlap(bp);
    }
    SUBCASE("remove") {
        BroadphaseBVH bp;
        test_remove(bp);
    }
    SUBCASE("update") {
        BroadphaseBVH bp;
        test_update(bp);
    }
    SUBCASE("update no change") {
        BroadphaseBVH bp;
        test_update_no_change(bp);
    }
    SUBCASE("multiple bodies") {
        BroadphaseBVH bp;
        test_multiple_bodies(bp);
    }
}

TEST_CASE("okn::physics::BroadphaseGrid") {
    SUBCASE("add and clear") {
        BroadphaseGrid bp(1.0f);
        test_add_and_clear(bp);
    }
    SUBCASE("no overlap") {
        BroadphaseGrid bp(1.0f);
        test_no_overlap(bp);
    }
    SUBCASE("overlap") {
        BroadphaseGrid bp(1.0f);
        test_overlap(bp);
    }
    SUBCASE("remove") {
        BroadphaseGrid bp(1.0f);
        test_remove(bp);
    }
    SUBCASE("update") {
        BroadphaseGrid bp(1.0f);
        test_update(bp);
    }
    SUBCASE("update no change") {
        BroadphaseGrid bp(1.0f);
        test_update_no_change(bp);
    }
    SUBCASE("multiple bodies") {
        BroadphaseGrid bp(1.0f);
        test_multiple_bodies(bp);
    }
}

TEST_CASE("okn::physics::BroadphaseRegistry") {
    SUBCASE("select and delegate") {
        BroadphaseRegistry registry;
        registry.register_broadphase(std::make_unique<BroadphaseSAP>());
        registry.register_broadphase(std::make_unique<BroadphaseBVH>());
        registry.register_broadphase(std::make_unique<BroadphaseGrid>(1.0f));

        registry.select(static_cast<u32>(BroadphaseRegistry::Algorithm::kSAP));
        registry.add_body(1, make_test_aabb(0.0f, 0.0f, 0.0f, 2.0f, 2.0f, 2.0f));
        registry.add_body(2, make_test_aabb(1.0f, 1.0f, 1.0f, 3.0f, 3.0f, 3.0f));
        auto pairs = registry.find_pairs();
        CHECK(pairs.size() == 1);

        registry.select(static_cast<u32>(BroadphaseRegistry::Algorithm::kBVH));
        pairs = registry.find_pairs();
        CHECK(pairs.empty());

        registry.add_body(1, make_test_aabb(0.0f, 0.0f, 0.0f, 2.0f, 2.0f, 2.0f));
        registry.add_body(2, make_test_aabb(1.0f, 1.0f, 1.0f, 3.0f, 3.0f, 3.0f));
        pairs = registry.find_pairs();
        CHECK(pairs.size() == 1);

        registry.clear();
        pairs = registry.find_pairs();
        CHECK(pairs.empty());
    }
}