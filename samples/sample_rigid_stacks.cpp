// Rigid-body stacking demo on the Jolt-backed IPhysicsWorld. Drops a stack of boxes
// onto the ground and reports settling + total energy.

#include <okn/physics/impl/physics_factory.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <cstdio>
#include <vector>

using namespace okn::physics;
using okn::math::Vec3;

int main() {
    std::printf("=== Rigid-body stacking demo (Jolt backend) ===\n\n");

    auto world = make_jolt_physics_world();
    world->set_gravity({0.0f, -9.81f, 0.0f});

    Box ground_shape{Vec3{50.0f, 0.5f, 50.0f}};
    RigidBody ground;
    ground.type = BodyType::kStatic;
    ground.position = {0.0f, -0.5f, 0.0f};
    ground.inv_mass = 0.0f;
    ground.set_shape(&ground_shape);
    world->create_body(ground);

    Box box_shape{Vec3{0.5f, 0.5f, 0.5f}};
    std::vector<u32> ids;
    for (int i = 0; i < 5; ++i) {
        RigidBody b;
        b.position = {0.0f, 1.0f + static_cast<f32>(i) * 1.05f, 0.0f};
        b.mass = 1.0f; b.inv_mass = 1.0f;
        b.set_shape(&box_shape);
        ids.push_back(world->create_body(b));
    }

    std::printf("%4s %8s %8s %8s\n", "Step", "TopY", "BottomY", "Energy");
    for (int step = 0; step < 300; ++step) {
        world->step(0.016f);
        if (step % 30 == 0) {
            auto* top = world->get_body(ids.back());
            auto* bottom = world->get_body(ids.front());
            std::printf("%4d %8.2f %8.2f %8.1f\n", step,
                        top ? top->position.y : 0.0f,
                        bottom ? bottom->position.y : 0.0f,
                        world->compute_energy());
        }
    }

    bool stacked = true;
    for (size_t i = 1; i < ids.size(); ++i) {
        if (world->get_body(ids[i])->position.y <= world->get_body(ids[i - 1])->position.y) stacked = false;
    }
    std::printf("\nStack: %s\n", stacked ? "PASSED (order preserved)" : "WARNING (collapsed)");
    return 0;
}
