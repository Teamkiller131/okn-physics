#include <okn/physics/world.hpp>
#include <okn/physics/dynamics/integrator.hpp>
#include <okn/physics/physics_types.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/physics/shapes/capsule.hpp>
#include <okn/physics/shapes/cylinder.hpp>
#include <unordered_map>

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

    // Solve joints — apply multiple iterations for convergence
    for (u32 iter = 0; iter < 1; ++iter) {
        for (auto& joint : joints_) {
            if (joint) joint->solve(dt);
        }
    }

    cache_contacts(contacts);       // save for next frame

    // ══ CCD ══════════════════════════════════════════════
    for (auto& body : bodies_) {
        if (!body.ccd_enabled || body.type != BodyType::kDynamic || body.asleep) continue;

        CcdToi ccd(ccd_config_);
        for (auto& other : bodies_) {
            if (&other == &body || other.type != BodyType::kStatic) continue;
            auto* sa = body.get_shape();
            auto* sb = other.get_shape();
            if (!sa || !sb) continue;

            auto toi_result = ccd.compute(*sa, body.position - body.linear_velocity*dt,
                                          body.linear_velocity,
                                          *sb, other.position, {0,0,0});
            if (toi_result.hit && toi_result.toi < dt) {
                // Move body to collision time and apply bounce
                body.position = {body.position.x + body.linear_velocity.x * (toi_result.toi - dt),
                                 body.position.y + body.linear_velocity.y * (toi_result.toi - dt),
                                 body.position.z + body.linear_velocity.z * (toi_result.toi - dt)};
                // Reflect velocity
                f32 vn = body.linear_velocity.x*toi_result.hit_normal.x +
                         body.linear_velocity.y*toi_result.hit_normal.y +
                         body.linear_velocity.z*toi_result.hit_normal.z;
                if (vn < 0) {
                    f32 rest = body.material.restitution * other.material.restitution;
                    body.linear_velocity.x -= (1+rest)*vn*toi_result.hit_normal.x;
                    body.linear_velocity.y -= (1+rest)*vn*toi_result.hit_normal.y;
                    body.linear_velocity.z -= (1+rest)*vn*toi_result.hit_normal.z;
                }
                break; // only process first CCD hit per body
        }
    }
}
}

auto PhysicsWorld::body_count() const -> usize {
    return bodies_.size() - free_ids_.size();
}

auto PhysicsWorld::compute_energy() const -> f32 {
    f32 total = 0;
    for (auto& body : bodies_) {
        if (body.type != BodyType::kDynamic) continue;
        // Translational KE
        Vec3 v = body.linear_velocity;
        total += 0.5f * body.mass * (v.x*v.x + v.y*v.y + v.z*v.z);
        // Rotational KE
        Vec3 w = body.angular_velocity;
        total += 0.5f * (body.inertia_tensor.x*w.x*w.x + body.inertia_tensor.y*w.y*w.y + body.inertia_tensor.z*w.z*w.z);
        // Gravitational PE
        total += body.mass * 9.81f * body.position.y;
    }
    return total;
}

void PhysicsWorld::broadphase_step(std::vector<std::pair<u32, u32>>& pairs) {
    broadphase_.clear();
    for (auto& body : bodies_) {
        // Include asleep bodies too — they remain collidable. An awake body must be
        // able to rest on a sleeping one; otherwise it falls through. Waking of a
        // sleeping body that gets loaded is handled in narrowphase_step.
        broadphase_.add_body(body.body_id, body.world_aabb());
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
            // Wake a sleeping dynamic body when a non-static, awake body rests on it,
            // so a stack does not fall through a box that fell asleep first. Bodies
            // resting on static geometry are left asleep (the common, desirable case).
            if (body_a->asleep && body_a->type == BodyType::kDynamic &&
                body_b->type != BodyType::kStatic && !body_b->asleep) {
                sleep_mgr_.wake(*body_a);
            }
            if (body_b->asleep && body_b->type == BodyType::kDynamic &&
                body_a->type != BodyType::kStatic && !body_a->asleep) {
                sleep_mgr_.wake(*body_b);
            }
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

    // Integrate external forces (gravity) into velocity BEFORE the solver so the
    // contact solver can cancel the gravity-induced approach velocity. Otherwise a
    // resting body carries a permanent ~g*dt residual (the solver runs before gravity
    // is applied, then integrate() re-adds it uncancelled). Forces are zeroed here so
    // integrate_bodies() only advances positions — free-fall arithmetic is unchanged
    // (still v += g*dt then x += v*dt).
    for (auto* b : body_ptrs) {
        if (b->type != BodyType::kDynamic) continue;
        b->linear_velocity += b->force_accumulator * (b->inv_mass * dt);
        b->angular_velocity.x += b->inv_inertia_tensor.x * b->torque_accumulator.x * dt;
        b->angular_velocity.y += b->inv_inertia_tensor.y * b->torque_accumulator.y * dt;
        b->angular_velocity.z += b->inv_inertia_tensor.z * b->torque_accumulator.z * dt;
        b->force_accumulator = Vec3::zero();
        b->torque_accumulator = Vec3::zero();
    }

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
    // Build hash map: body_id → list of previous contacts involving that body
    std::unordered_map<u32, std::vector<ContactManifold*>> prev_by_body;
    for (auto& pc : prev_contacts_) {
        prev_by_body[pc.body_a].push_back(&pc);
        if (pc.body_b != pc.body_a) prev_by_body[pc.body_b].push_back(&pc);
    }

    for (auto& nc : contacts) {
        u32 dyn_id = 0;
        RigidBody* ba = get_body(nc.body_a);
        RigidBody* bb = get_body(nc.body_b);
        if (ba && ba->type != BodyType::kStatic) dyn_id = nc.body_a;
        else if (bb && bb->type != BodyType::kStatic) dyn_id = nc.body_b;
        if (dyn_id == 0) continue;

        // O(1) lookup instead of O(n) linear scan
        auto it = prev_by_body.find(dyn_id);
        if (it == prev_by_body.end()) continue;

        for (auto* pc : it->second) {
            // Direct body-pair warm-start: copy accumulated without point matching
            for (size_t i = 0; i < nc.points.size() && i < pc->points.size(); i++) {
                nc.points[i].accumulated_normal_impulse = pc->points[i].accumulated_normal_impulse;
            }
        }
    }
}

void PhysicsWorld::cache_contacts(const std::vector<ContactManifold>& contacts) {
    prev_contacts_ = contacts;
}

auto PhysicsWorld::create_joint(const JointDesc& desc) -> Joint* {
    auto j = std::make_unique<Joint>(*this, desc);
    Joint* ptr = j.get();
    joints_.push_back(std::move(j));
    return ptr;
}

void PhysicsWorld::destroy_joint(Joint* joint) {
    auto it = std::find_if(joints_.begin(), joints_.end(),
        [joint](auto& j) { return j.get() == joint; });
    if (it != joints_.end()) joints_.erase(it);
}

auto PhysicsWorld::raycast(const Vec3& origin, const Vec3& dir, f32 max_dist) const -> RaycastHit {
    RaycastHit best{};
    best.distance = max_dist;
    for (auto& body : bodies_) {
        if (body.asleep || body.type == BodyType::kStatic) continue; // skip statics, hit dynamics only
        auto* shape = body.get_shape();
        if (!shape) continue;
        RaycastHit hit;
        auto st = static_cast<ShapeType>(shape->type_id());
        switch (st) {
        case ShapeType::kSphere: {
            auto* s = static_cast<const Sphere*>(shape);
            hit = raycast_sphere(origin, dir, body.position, s->radius());
            break;
        }
        case ShapeType::kBox: {
            auto* b = static_cast<const Box*>(shape);
            hit = raycast_box(origin, dir, body.position, b->half_extents(),
                              body.rotation.x, body.rotation.y, body.rotation.z, body.rotation.w);
            break;
        }
        case ShapeType::kCapsule: {
            auto* c = static_cast<const Capsule*>(shape);
            hit = raycast_capsule(origin, dir, body.position, c->radius(), c->half_height());
            break;
        }
        case ShapeType::kCylinder: {
            auto* c = static_cast<const Cylinder*>(shape);
            hit = raycast_cylinder(origin, dir, body.position, c->radius(), c->half_height());
            break;
        }
        case ShapeType::kCone:
        case ShapeType::kHull:
        case ShapeType::kMesh: {
            // Fallback: bounding sphere from AABB
            auto ab = shape->aabb();
            f32 hx=(ab.max.x-ab.min.x)*0.5f, hy=(ab.max.y-ab.min.y)*0.5f, hz=(ab.max.z-ab.min.z)*0.5f;
            f32 r = std::sqrt(hx*hx+hy*hy+hz*hz);
            hit = raycast_sphere(origin, dir, body.position, r);
            break;
        }
        default:
            continue;
        }
        if (hit.hit && hit.distance < best.distance) {
            best = hit;
            best.body_id = body.body_id;
        }
    }
    return best;
}

} // namespace okn::physics
