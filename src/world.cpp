#include <okn/physics/world.hpp>
#include <okn/physics/dynamics/integrator.hpp>
#include <okn/physics/physics_types.hpp>

namespace okn::physics {

PhysicsWorld::PhysicsWorld() = default;

auto PhysicsWorld::create_body(const RigidBody& desc) -> u32 {
    u32 id;
    if (!free_ids_.empty()) {
        id = free_ids_.back();
        free_ids_.pop_back();
        bodies_[id] = desc;
        bodies_[id].body_id = id;
    } else {
        id = static_cast<u32>(bodies_.size());
        RigidBody body = desc;
        body.body_id = id;
        bodies_.push_back(std::move(body));
    }
    return id;
}

void PhysicsWorld::destroy_body(u32 body_id) {
    if (body_id < bodies_.size()) {
        bodies_[body_id] = RigidBody{};
        free_ids_.push_back(body_id);
    }
}

auto PhysicsWorld::get_body(u32 body_id) -> RigidBody* {
    if (body_id < bodies_.size()) {
        return &bodies_[body_id];
    }
    return nullptr;
}

void PhysicsWorld::step(f32 dt) {
    for (auto& body : bodies_) {
        if (body.type == BodyType::kDynamic && !body.asleep) {
            body.apply_force(gravity_ * body.mass, body.position);
        }
    }

    std::vector<std::pair<u32, u32>> pairs;
    broadphase_step(pairs);

    std::vector<ContactManifold> contacts;
    narrowphase_step(pairs, contacts);

    warm_start_contacts(contacts);  // carry over accumulated impulse from prev frame

    integrate_step(dt, contacts);

    cache_contacts(contacts);       // save for next frame
}

auto PhysicsWorld::body_count() const -> usize {
    return bodies_.size() - free_ids_.size();
}

void PhysicsWorld::broadphase_step(std::vector<std::pair<u32, u32>>& pairs) {
    broadphase_.clear();
    for (auto& body : bodies_) {
        if (!body.asleep) {
            broadphase_.add_body(body.body_id, body.world_aabb());
        }
    }
    pairs = broadphase_.find_pairs();
}

void PhysicsWorld::narrowphase_step(const std::vector<std::pair<u32, u32>>& pairs,
                                    std::vector<ContactManifold>& contacts) {
    for (const auto& [id_a, id_b] : pairs) {
        auto* body_a = get_body(id_a);
        auto* body_b = get_body(id_b);
        if (!body_a || !body_b) continue;

        if (body_a->asleep && body_b->asleep) continue;
        if (body_a->type == BodyType::kStatic && body_b->type == BodyType::kStatic) continue;

        CollisionShapeData sd_a;
        sd_a.position = body_a->position;
        sd_a.rotation = body_a->rotation;
        auto* s_a = body_a->get_shape();
        if (s_a) { sd_a.type = static_cast<ShapeType>(s_a->type_id()); sd_a.shape_specific_data = s_a; } else { sd_a.type = ShapeType::kNotSet; sd_a.shape_specific_data = nullptr; }

        CollisionShapeData sd_b;
        sd_b.position = body_b->position;
        sd_b.rotation = body_b->rotation;
        auto* s_b = body_b->get_shape();
        if (s_b) { sd_b.type = static_cast<ShapeType>(s_b->type_id()); sd_b.shape_specific_data = s_b; } else { sd_b.type = ShapeType::kNotSet; sd_b.shape_specific_data = nullptr; }

        auto manifold = collision_dispatch_.detect(sd_a, sd_b);
        manifold.body_a = body_a->body_id;
        manifold.body_b = body_b->body_id;
        if (!manifold.points.empty()) {
            contacts.push_back(std::move(manifold));
        }
    }
}

void PhysicsWorld::integrate_step(f32 dt, std::vector<ContactManifold>& contacts) {
    std::vector<RigidBody*> body_ptrs;
    body_ptrs.reserve(bodies_.size());
    for (auto& body : bodies_) {
        if (!body.asleep) {
            body_ptrs.push_back(&body);
        }
    }

    auto islands = island_builder_.build_islands(body_ptrs, contacts);

    for (auto& island : islands) {
        solver_.solve(island, contacts, dt);
    }

    for (auto& island : islands) {
        integrate_bodies(island, dt);
    }

    for (auto& body : bodies_) {
        clear_forces(body);
        sleep_mgr_.update(body, dt);
    }
}

void PhysicsWorld::warm_start_contacts(std::vector<ContactManifold>& contacts) {
    for (auto& nc : contacts) {
        for (auto& pc : prev_contacts_) {
            if (pc.body_a == nc.body_a && pc.body_b == nc.body_b) {
                // Copy accumulated impulse from old contact points
                for (auto& ncp : nc.points) {
                    for (auto& pcp : pc.points) {
                        // Match by proximity
                        float dx = ncp.position.x - pcp.position.x;
                        float dy = ncp.position.y - pcp.position.y;
                        float dz = ncp.position.z - pcp.position.z;
                        if (dx*dx + dy*dy + dz*dz < 0.01f) {
                            ncp.accumulated_normal_impulse = pcp.accumulated_normal_impulse;
                            break;
                        }
                    }
                }
                break;
            }
        }
    }
}

void PhysicsWorld::cache_contacts(const std::vector<ContactManifold>& contacts) {
    prev_contacts_ = contacts;
}

} // namespace okn::physics
