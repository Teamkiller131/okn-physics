#pragma once

// Trigger volumes — the reusable layer between the raw sensor/contact-phase API
// (RigidBody::is_sensor + drain_contacts' Enter/Stay/Exit) and game code. A TriggerSet
// owns static sensor boxes and routes each frame's drained ContactEvents to per-trigger
// on_enter / on_stay / on_exit callbacks: checkpoints, pickups, damage zones, exit gates.
//
// Usage (once per frame, after the world has stepped):
//     trigger_set.dispatch(world.drain_contacts());
//
// Two caveats callers must own:
//  - A kinematic CharacterController is NOT a contact body — to trigger on the player,
//    drive a small kinematic proxy body (set_transform to the character position each
//    frame, collision-masked so it only meets triggers) and let THAT overlap the sensor.
//  - Callbacks run inside dispatch(): do not destroy the TriggerSet or its physics world
//    from a callback (defer level changes to after dispatch returns).

#include <okn/physics/api/physics_world.hpp>
#include <okn/physics/shapes/box.hpp>

#include <functional>
#include <memory>
#include <unordered_map>
#include <vector>

namespace okn::physics {

class TriggerSet {
public:
    // (trigger_body, other_body) — `other` is whatever overlapped the sensor.
    using Callback = std::function<void(u32 trigger_body, u32 other_body)>;

    struct Callbacks {
        Callback on_enter;
        Callback on_stay;
        Callback on_exit;
    };

    explicit TriggerSet(IPhysicsWorld& world) : world_(&world) {}
    ~TriggerSet() {
        for (const auto& [id, t] : triggers_) { world_->destroy_body(id); }
    }
    TriggerSet(const TriggerSet&) = delete;
    TriggerSet& operator=(const TriggerSet&) = delete;

    // Create a static sensor box at `center` and register its callbacks. Returns the
    // sensor's body id. group/mask follow the engine's mutual-mask layer rule — mask
    // the trigger to the proxy's group (and vice versa) to keep it out of gameplay.
    auto add_box(const Vec3& center, const Vec3& half_extents, Callbacks cbs,
                 u32 group = 0, u32 mask = 0xFFFFFFFF) -> u32 {
        auto shape = std::make_unique<Box>(half_extents);
        RigidBody d;
        d.type = BodyType::kStatic;
        d.position = center;
        d.inv_mass = 0.0f;
        d.is_sensor = true;
        d.collision_group = group;
        d.collision_mask = mask;
        d.set_shape(shape.get());
        const u32 id = world_->create_body(d);
        triggers_[id] = std::move(cbs);
        shapes_.push_back(std::move(shape));
        return id;
    }

    // Unregister + destroy one trigger body.
    void remove(u32 trigger_body) {
        if (triggers_.erase(trigger_body) > 0) { world_->destroy_body(trigger_body); }
    }

    // Route one frame's drained contacts to the registered callbacks. Events that
    // involve no registered trigger are ignored, so a game can share the same
    // drain_contacts() result with its other consumers (impact sounds, scoring).
    void dispatch(const std::vector<ContactEvent>& events) {
        for (const ContactEvent& e : events) {
            route(e.body_a, e.body_b, e.phase);
            route(e.body_b, e.body_a, e.phase);
        }
    }

    [[nodiscard]] auto size() const -> usize { return triggers_.size(); }

private:
    void route(u32 maybe_trigger, u32 other, ContactPhase phase) {
        const auto it = triggers_.find(maybe_trigger);
        if (it == triggers_.end()) { return; }
        const Callback& cb = phase == ContactPhase::Enter ? it->second.on_enter
                           : phase == ContactPhase::Stay  ? it->second.on_stay
                                                          : it->second.on_exit;
        if (cb) { cb(maybe_trigger, other); }
    }

    IPhysicsWorld* world_;
    std::unordered_map<u32, Callbacks> triggers_;
    std::vector<std::unique_ptr<Box>> shapes_;
};

} // namespace okn::physics
