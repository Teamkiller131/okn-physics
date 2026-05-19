#include <okn/physics/character/character_controller.hpp>
#include <okn/physics/world.hpp>
#include <cmath>

namespace okn::physics {

CharacterController::CharacterController(PhysicsWorld& world, const CharacterControllerSettings& settings)
    : world_(&world), settings_(settings) {}

CharacterController::~CharacterController() { if(body_id_ != 0) world_->destroy_body(body_id_); }

auto CharacterController::create(const Vec3& pos) -> u32 {
    RigidBodyDesc desc{};
    desc.type = BodyType::kDynamic;
    desc.position = pos;
    body_id_ = world_->create_body(desc);
    return body_id_;
}

void CharacterController::destroy() { if(body_id_) { world_->destroy_body(body_id_); body_id_ = 0; } }

void CharacterController::move(const Vec3& disp) {
    auto* body = world_->get_body(body_id_);
    if (!body) return;
    body->position.x += disp.x;
    body->position.y += disp.y;
    body->position.z += disp.z;
}

auto CharacterController::is_on_ground() const -> bool { return on_ground_; }

void CharacterController::jump(f32 velocity) {
    auto* body = world_->get_body(body_id_);
    if (body && on_ground_) { body->linear_velocity.y = velocity; on_ground_ = false; }
}

auto CharacterController::position() const -> Vec3 {
    auto* body = world_->get_body(body_id_);
    return body ? body->position : Vec3{};
}

void CharacterController::set_position(const Vec3& pos) {
    auto* body = world_->get_body(body_id_);
    if (body) body->position = pos;
}

} // namespace okn::physics