#pragma once

#include <okn/physics/physics_types.hpp>
#include <okn/math/algebra/vec3.hpp>

namespace okn::physics {

class PhysicsWorld;

struct JointDesc {
    u32 body_a = 0;
    u32 body_b = 0;
    Vec3 anchor{};
    Vec3 axis{1,0,0};
    JointType type = JointType::kBall;
    f32 min_limit = 0;
    f32 max_limit = 0;
};

class Joint {
public:
    Joint(PhysicsWorld& world, const JointDesc& desc);
    ~Joint();
    auto is_valid() const -> bool { return body_a_ != 0 && body_b_ != 0; }
    auto type() const -> JointType { return desc_.type; }

private:
    PhysicsWorld* world_;
    JointDesc desc_;
    u32 body_a_ = 0;
    u32 body_b_ = 0;
};

} // namespace okn::physics