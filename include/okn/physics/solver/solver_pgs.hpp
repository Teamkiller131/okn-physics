#pragma once

#include <okn/physics/solver/solver.hpp>

namespace okn::physics {

class PgsSolver : public ISolver {
public:
    struct Config {
        u32 iterations = 30;
        f32 baumgarte = 0.5f;
        f32 slop = 0.005f;
    };

    explicit PgsSolver(const Config& config = {});

    void solve(const std::vector<RigidBody*>& island,
               std::vector<ContactManifold>& contacts, f32 dt) override;

private:
    Config config_;

    void solve_contact(ContactPoint& cp, RigidBody& a, RigidBody& b, f32 dt);
    void apply_bounce(ContactPoint& cp, RigidBody& a, RigidBody& b, f32 dt);
    void apply_friction(ContactPoint& cp, RigidBody& a, RigidBody& b, f32 dt);
};

} // namespace okn::physics
