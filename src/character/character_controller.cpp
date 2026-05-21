#include <okn/physics/character/character_controller.hpp>
#include <okn/physics/world.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/shapes/capsule.hpp>
#include <okn/physics/detection/raycast.hpp>
#include <cmath>

namespace okn::physics {

CharacterController::CharacterController(PhysicsWorld& world, const CharacterControllerSettings& settings)
    : world_(&world), settings_(settings) {}

CharacterController::~CharacterController() { destroy(); }

auto CharacterController::create(const Vec3& position) -> u32 {
    auto* cap = new Capsule(settings_.capsule_radius, settings_.capsule_height * 0.5f);
    RigidBody body;
    body.position = position;
    body.type = BodyType::kDynamic;
    body.mass = 1.0f;
    body.inv_mass = 1.0f;
    body.material.friction = 0.0f;
    body.material.restitution = 0.0f;
    body.set_shape(cap);
    body_id_ = world_->create_body(body);
    return body_id_;
}

void CharacterController::destroy() {
    if (body_id_ != 0) { world_->destroy_body(body_id_); body_id_ = 0; }
}

auto CharacterController::position() const -> Vec3 {
    auto* b = world_->get_body(body_id_);
    return b ? b->position : Vec3{};
}

void CharacterController::set_position(const Vec3& pos) {
    auto* b = world_->get_body(body_id_);
    if (b) b->position = pos;
}

void CharacterController::move(const Vec3& displacement) {
    auto* body = world_->get_body(body_id_);
    if (!body) return;
    Vec3 start = body->position;
    Vec3 end = {start.x+displacement.x, start.y+displacement.y, start.z+displacement.z};
    f32 dist = std::sqrt(displacement.x*displacement.x+displacement.y*displacement.y+displacement.z*displacement.z);
    if (dist<0.0001f) return;
    Vec3 dir = {displacement.x/dist, displacement.y/dist, displacement.z/dist};
    auto hit = world_->raycast(start, dir, dist);
    if (hit.hit && hit.distance < dist) {
        f32 md = std::max(0.0f, hit.distance-settings_.skin_width-settings_.capsule_radius);
        body->position = {start.x+dir.x*md, start.y+dir.y*md, start.z+dir.z*md};
    } else {
        body->position = end;
    }
    auto ground = world_->raycast(body->position, {0,-1,0}, 0.5f);
    on_ground_ = ground.hit;
}

void CharacterController::jump(f32 vel) {
    auto* body = world_->get_body(body_id_);
    if (!body||!on_ground_) return;
    body->linear_velocity.y = vel;
    on_ground_ = false;
}

} // namespace okn::physics