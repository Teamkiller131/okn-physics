// Jolt Physics backend for IPhysicsWorld. ALL Jolt usage is confined to this
// translation unit (per the engine rule: no third-party headers in .hpp). The
// world keeps an okn RigidBody "mirror" per body whose transform/velocity are
// refreshed from Jolt after each step, so callers keep the existing RigidBody API.

#include <okn/physics/impl/physics_factory.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/shapes/capsule.hpp>
#include <okn/physics/shapes/hull.hpp>
#include <okn/physics/shapes/mesh.hpp>

#include <cmath>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#if defined(_MSC_VER)
#pragma warning(push, 0)
#endif
#include <Jolt/Jolt.h>
#include <Jolt/RegisterTypes.h>
#include <Jolt/Core/Factory.h>
#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Core/JobSystemSingleThreaded.h>
#include <Jolt/Physics/PhysicsSettings.h>
#include <Jolt/Physics/PhysicsSystem.h>
#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Collision/Shape/BoxShape.h>
#include <Jolt/Physics/Collision/Shape/SphereShape.h>
#include <Jolt/Physics/Collision/Shape/CapsuleShape.h>
#include <Jolt/Physics/Collision/Shape/ConvexHullShape.h>
#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Body/BodyLockMulti.h>
#include <Jolt/Physics/Constraints/FixedConstraint.h>
#include <Jolt/Physics/Constraints/PointConstraint.h>
#include <Jolt/Physics/Constraints/DistanceConstraint.h>
#include <Jolt/Physics/Constraints/HingeConstraint.h>
#include <Jolt/Physics/Constraints/SliderConstraint.h>
#include <Jolt/Physics/Collision/GroupFilter.h>
#include <Jolt/Physics/Collision/CollisionGroup.h>
#include <Jolt/Physics/Collision/ContactListener.h>
#include <Jolt/Physics/Character/CharacterVirtual.h>
#if defined(_MSC_VER)
#pragma warning(pop)
#endif

namespace okn::physics {

namespace {

// ── Collision layers ──────────────────────────────────────────────────────────
namespace Layers {
static constexpr JPH::ObjectLayer kNonMoving = 0;
static constexpr JPH::ObjectLayer kMoving = 1;
static constexpr JPH::ObjectLayer kNumLayers = 2;
}

namespace BPLayers {
static constexpr JPH::BroadPhaseLayer kNonMoving(0);
static constexpr JPH::BroadPhaseLayer kMoving(1);
static constexpr JPH::uint kNumLayers = 2;
}

class BPLayerInterface final : public JPH::BroadPhaseLayerInterface {
public:
    BPLayerInterface() {
        map_[Layers::kNonMoving] = BPLayers::kNonMoving;
        map_[Layers::kMoving] = BPLayers::kMoving;
    }
    JPH::uint GetNumBroadPhaseLayers() const override { return BPLayers::kNumLayers; }
    JPH::BroadPhaseLayer GetBroadPhaseLayer(JPH::ObjectLayer layer) const override { return map_[layer]; }
#if defined(JPH_EXTERNAL_PROFILE) || defined(JPH_PROFILE_ENABLED)
    const char* GetBroadPhaseLayerName(JPH::BroadPhaseLayer) const override { return "layer"; }
#endif
private:
    JPH::BroadPhaseLayer map_[Layers::kNumLayers];
};

class ObjectVsBPFilter final : public JPH::ObjectVsBroadPhaseLayerFilter {
public:
    bool ShouldCollide(JPH::ObjectLayer a, JPH::BroadPhaseLayer b) const override {
        if (a == Layers::kNonMoving) return b == BPLayers::kMoving;
        return true;  // moving collides with everything
    }
};

class ObjectPairFilter final : public JPH::ObjectLayerPairFilter {
public:
    bool ShouldCollide(JPH::ObjectLayer a, JPH::ObjectLayer b) const override {
        if (a == Layers::kNonMoving) return b == Layers::kMoving;
        return true;
    }
};

// One filter does two jobs, both keyed by each body's sub-group id (== its okn body
// id): (1) disables collision for specific jointed PAIRS that would interpenetrate;
// (2) honors per-body collision layers/masks — two bodies collide only if each one's
// mask includes the other's group bit (the engine's N-layer gameplay filter).
class PairCollisionFilter final : public JPH::GroupFilter {
public:
    void disable_pair(u32 a, u32 b) { disabled_.insert(key(a, b)); }
    void set_group_mask(u32 id, u32 group, u32 mask) { gm_[id] = {group, mask}; }
    void erase_body(u32 id) { gm_.erase(id); }

    bool CanCollide(const JPH::CollisionGroup& g1, const JPH::CollisionGroup& g2) const override {
        const u32 a = g1.GetSubGroupID(), b = g2.GetSubGroupID();
        if (!disabled_.empty() && disabled_.find(key(a, b)) != disabled_.end()) { return false; }
        const auto ia = gm_.find(a), ib = gm_.find(b);
        if (ia != gm_.end() && ib != gm_.end()) {
            const u32 ga = ia->second.first,  ma = ia->second.second;
            const u32 gb = ib->second.first,  mb = ib->second.second;
            // Mutual: each body's mask must contain the OTHER's group bit (group < 32).
            if (gb < 32u && (ma & (1u << gb)) == 0u) { return false; }
            if (ga < 32u && (mb & (1u << ga)) == 0u) { return false; }
        }
        return true;
    }
private:
    static u64 key(u32 a, u32 b) {
        return (a < b) ? ((static_cast<u64>(a) << 32) | b) : ((static_cast<u64>(b) << 32) | a);
    }
    std::unordered_set<u64> disabled_;
    std::unordered_map<u32, std::pair<u32, u32>> gm_;   // okn body id -> {group, mask}
};

// Records contact lifecycle events and resolves okn ids via the reverse map. ENTER is
// reported for every began-touching pair (the long-standing impact/score signal). STAY
// and EXIT are reported only when at least one body is a SENSOR (trigger volume), so
// plain collision consumers keep seeing only Enter and aren't flooded. The single-
// threaded job system runs contact callbacks on the stepping thread, so no locking.
class JoltContactListener final : public JPH::ContactListener {
public:
    std::vector<ContactEvent>* events = nullptr;
    const std::unordered_map<u32, u32>* reverse = nullptr;
    const std::unordered_set<u32>* sensors = nullptr;

    void OnContactAdded(const JPH::Body& b1, const JPH::Body& b2,
                        const JPH::ContactManifold&, JPH::ContactSettings&) override {
        emit(b1.GetID(), b2.GetID(), ContactPhase::Enter, false);
    }
    void OnContactPersisted(const JPH::Body& b1, const JPH::Body& b2,
                            const JPH::ContactManifold&, JPH::ContactSettings&) override {
        emit(b1.GetID(), b2.GetID(), ContactPhase::Stay, true);
    }
    void OnContactRemoved(const JPH::SubShapeIDPair& pair) override {
        emit(pair.GetBody1ID(), pair.GetBody2ID(), ContactPhase::Exit, true);
    }
private:
    void emit(JPH::BodyID a, JPH::BodyID b, ContactPhase phase, bool sensor_only) {
        if (events == nullptr || reverse == nullptr) { return; }
        const auto ia = reverse->find(a.GetIndexAndSequenceNumber());
        const auto ib = reverse->find(b.GetIndexAndSequenceNumber());
        if (ia == reverse->end() || ib == reverse->end()) { return; }
        if (sensor_only) {
            if (sensors == nullptr) { return; }
            if (sensors->count(ia->second) == 0 && sensors->count(ib->second) == 0) { return; }
        }
        events->push_back(ContactEvent{ia->second, ib->second, phase});
    }
};

static void jolt_trace(const char* fmt, ...) {
    va_list args; va_start(args, fmt);
    char buf[1024]; std::vsnprintf(buf, sizeof(buf), fmt, args);
    va_end(args);
    std::fprintf(stderr, "[Jolt] %s\n", buf);
}

#ifdef JPH_ENABLE_ASSERTS
static bool jolt_assert_failed(const char* expr, const char* msg, const char* file, JPH::uint line) {
    std::fprintf(stderr, "[Jolt ASSERT] %s:%u: (%s) %s\n", file, line, expr, msg ? msg : "");
    return true;  // breakpoint
}
#endif

// Global Jolt init (allocator + factory + type registration), done once per process.
void ensure_jolt_initialized() {
    static const bool done = [] {
        JPH::RegisterDefaultAllocator();
        JPH::Trace = jolt_trace;
        JPH_IF_ENABLE_ASSERTS(JPH::AssertFailed = jolt_assert_failed;)
        JPH::Factory::sInstance = new JPH::Factory();
        JPH::RegisterTypes();
        return true;
    }();
    (void)done;
}

inline JPH::Vec3 to_jph(const Vec3& v) { return JPH::Vec3(v.x, v.y, v.z); }
inline JPH::RVec3 to_jph_r(const Vec3& v) { return JPH::RVec3(v.x, v.y, v.z); }
inline Vec3 from_jph(JPH::Vec3Arg v) { return {static_cast<f32>(v.GetX()), static_cast<f32>(v.GetY()), static_cast<f32>(v.GetZ())}; }
inline Vec3 from_jph_r(JPH::RVec3Arg v) { return {static_cast<f32>(v.GetX()), static_cast<f32>(v.GetY()), static_cast<f32>(v.GetZ())}; }

JPH::Ref<JPH::Shape> make_shape(const RigidBody& desc) {
    ICollisionShape* s = desc.get_shape();
    if (!s) return JPH::Ref<JPH::Shape>(new JPH::SphereShape(0.5f));
    switch (static_cast<ShapeType>(s->type_id())) {
    case ShapeType::kBox: {
        Vec3 he = static_cast<const Box*>(s)->half_extents();
        return JPH::Ref<JPH::Shape>(new JPH::BoxShape(JPH::Vec3(he.x, he.y, he.z)));
    }
    case ShapeType::kSphere:
        return JPH::Ref<JPH::Shape>(new JPH::SphereShape(static_cast<const Sphere*>(s)->radius()));
    case ShapeType::kCapsule: {
        const auto* c = static_cast<const Capsule*>(s);
        return JPH::Ref<JPH::Shape>(new JPH::CapsuleShape(c->half_height(), c->radius()));
    }
    case ShapeType::kHull: {
        const auto* h = static_cast<const Hull*>(s);
        JPH::Array<JPH::Vec3> pts;
        pts.reserve(h->points().size());
        for (const auto& p : h->points()) pts.push_back(JPH::Vec3(p.x, p.y, p.z));
        JPH::ConvexHullShapeSettings settings(pts);
        JPH::Shape::ShapeResult result = settings.Create();
        if (result.IsValid()) return result.Get();
        std::fprintf(stderr, "[okn-physics] warning: convex hull creation failed (%s); "
                             "using a 0.5 sphere fallback\n", result.GetError().c_str());
        return JPH::Ref<JPH::Shape>(new JPH::SphereShape(0.5f));
    }
    case ShapeType::kMesh: {
        // Triangle mesh — for STATIC geometry (Jolt mesh shapes are non-convex).
        const auto* m = static_cast<const Mesh*>(s);
        JPH::VertexList verts;
        verts.reserve(m->vertices().size());
        for (const auto& v : m->vertices()) verts.push_back(JPH::Float3(v.x, v.y, v.z));
        JPH::IndexedTriangleList tris;
        const auto& idx = m->triangle_indices();
        for (std::size_t i = 0; i + 3 <= idx.size(); i += 3) {
            tris.push_back(JPH::IndexedTriangle(idx[i], idx[i + 1], idx[i + 2], 0));
        }
        if (verts.empty() || tris.empty()) {
            std::fprintf(stderr, "[okn-physics] warning: mesh shape has no vertices/triangles; "
                                 "using a 0.5 sphere fallback\n");
            return JPH::Ref<JPH::Shape>(new JPH::SphereShape(0.5f));
        }
        JPH::MeshShapeSettings settings(verts, tris);
        JPH::Shape::ShapeResult result = settings.Create();
        if (result.IsValid()) return result.Get();
        std::fprintf(stderr, "[okn-physics] warning: mesh creation failed (%s); "
                             "using a 0.5 sphere fallback\n", result.GetError().c_str());
        return JPH::Ref<JPH::Shape>(new JPH::SphereShape(0.5f));
    }
    default:
        // Cylinder / Cone / Heightfield are not yet mapped to Jolt. Warn loudly
        // rather than silently simulating the body as a 0.5 sphere (a latent
        // correctness trap — the body would collide as a shape it was not given).
        std::fprintf(stderr, "[okn-physics] warning: shape type %d has no Jolt mapping; "
                             "using a 0.5 sphere fallback (body will not collide as authored)\n",
                     static_cast<int>(s->type_id()));
        return JPH::Ref<JPH::Shape>(new JPH::SphereShape(0.5f));
    }
}

// Runs ensure_jolt_initialized() before any later member (temp allocator, job
// system) is constructed — those allocate through Jolt's allocator, which must be
// registered first. Member-init runs in declaration order, so this is declared first.
struct JoltInitGuard {
    JoltInitGuard() { ensure_jolt_initialized(); }
};

class JoltPhysicsWorld final : public IPhysicsWorld {
public:
    JoltPhysicsWorld() {
        group_filter_ = new PairCollisionFilter();  // after init_guard_ registered the allocator
        physics_system_.Init(kMaxBodies, 0, kMaxBodyPairs, kMaxContacts,
                             bp_layer_interface_, object_vs_bp_filter_, object_pair_filter_);
        physics_system_.SetGravity(JPH::Vec3(0.0f, -9.81f, 0.0f));
        contact_listener_.events = &contacts_;
        contact_listener_.reverse = &jph_reverse_;
        contact_listener_.sensors = &sensor_ids_;
        physics_system_.SetContactListener(&contact_listener_);
    }

    auto create_body(const RigidBody& desc) -> u32 override {
        JPH::BodyInterface& bi = physics_system_.GetBodyInterface();
        JPH::Ref<JPH::Shape> shape = make_shape(desc);

        const bool is_static = (desc.type == BodyType::kStatic);
        const JPH::EMotionType motion = is_static ? JPH::EMotionType::Static
                                       : (desc.type == BodyType::kKinematic ? JPH::EMotionType::Kinematic
                                                                            : JPH::EMotionType::Dynamic);
        const JPH::ObjectLayer layer = is_static ? Layers::kNonMoving : Layers::kMoving;

        JPH::BodyCreationSettings settings(shape.GetPtr(), to_jph_r(desc.position),
                                           JPH::Quat(desc.rotation.x, desc.rotation.y, desc.rotation.z, desc.rotation.w),
                                           motion, layer);
        settings.mLinearVelocity = to_jph(desc.linear_velocity);
        settings.mAngularVelocity = to_jph(desc.angular_velocity);
        settings.mFriction = desc.material.friction;
        settings.mRestitution = desc.material.restitution;
        if (!is_static && desc.mass > 0.0f) {
            settings.mOverrideMassProperties = JPH::EOverrideMassProperties::CalculateInertia;
            settings.mMassPropertiesOverride.mMass = desc.mass;
        }
        if (desc.ccd_enabled) settings.mMotionQuality = JPH::EMotionQuality::LinearCast;

        const u32 id = next_id_++;
        // Sub-group id = okn body id, so the pair filter can disable joint pairs AND
        // look up this body's collision layer/mask.
        settings.mCollisionGroup = JPH::CollisionGroup(group_filter_.GetPtr(), 0,
                                                       static_cast<JPH::CollisionGroup::SubGroupID>(id));
        // The mask is 32 bits, so groups are 0..31. Clamp an out-of-range group (and warn)
        // rather than letting the shift-guard silently fail OPEN (a group-40 body would
        // ignore its own mask and collide with everything).
        u32 group = desc.collision_group;
        if (group >= 32u) {
            std::fprintf(stderr, "[okn-physics] collision_group %u out of range (0..31); clamped to 31\n", group);
            group = 31u;
        }
        group_filter_->set_group_mask(id, group, desc.collision_mask);
        settings.mIsSensor = desc.is_sensor;
        settings.mAllowSleeping = desc.allow_sleep;
        if (desc.is_sensor) { sensor_ids_.insert(id); }

        JPH::BodyID bid = bi.CreateAndAddBody(settings, is_static ? JPH::EActivation::DontActivate
                                                                  : JPH::EActivation::Activate);
        jolt_ids_[id] = bid;
        jph_reverse_[bid.GetIndexAndSequenceNumber()] = id;  // for contact-event id resolution
        RigidBody mirror = desc;
        mirror.body_id = id;
        mirrors_[id] = mirror;
        needs_optimize_ = true;
        return id;
    }

    void destroy_body(u32 body_id) override {
        auto it = jolt_ids_.find(body_id);
        if (it == jolt_ids_.end()) return;
        JPH::BodyInterface& bi = physics_system_.GetBodyInterface();
        bi.RemoveBody(it->second);   // NOTE: Jolt defers the removal's OnContactRemoved to the next
                                     // step, after the id maps below are erased — so a body destroyed
                                     // mid-overlap does NOT emit a final Exit (documented on is_sensor).
        jph_reverse_.erase(it->second.GetIndexAndSequenceNumber());
        bi.DestroyBody(it->second);
        jolt_ids_.erase(it);
        mirrors_.erase(body_id);
        group_filter_->erase_body(body_id);
        sensor_ids_.erase(body_id);
    }

    auto get_body(u32 body_id) -> RigidBody* override {
        auto it = mirrors_.find(body_id);
        return (it == mirrors_.end()) ? nullptr : &it->second;
    }

    void step(f32 dt) override {
        if (needs_optimize_) { physics_system_.OptimizeBroadPhase(); needs_optimize_ = false; }
        physics_system_.Update(dt, 1, &temp_allocator_, &job_system_);
        JPH::BodyInterface& bi = physics_system_.GetBodyInterface();
        for (auto& [id, bid] : jolt_ids_) {
            RigidBody& m = mirrors_[id];
            m.position = from_jph_r(bi.GetPosition(bid));
            JPH::Quat q = bi.GetRotation(bid);
            m.rotation = {q.GetX(), q.GetY(), q.GetZ(), q.GetW()};
            m.linear_velocity = from_jph(bi.GetLinearVelocity(bid));
            m.angular_velocity = from_jph(bi.GetAngularVelocity(bid));
        }
    }

    void set_gravity(const Vec3& gravity) override {
        physics_system_.SetGravity(to_jph(gravity));
    }

    auto body_count() const -> usize override { return mirrors_.size(); }

    auto compute_energy() const -> f32 override {
        const Vec3 g = from_jph(physics_system_.GetGravity());
        const f32 g_mag = std::sqrt(g.x * g.x + g.y * g.y + g.z * g.z);
        f32 total = 0.0f;
        for (const auto& [id, m] : mirrors_) {
            if (m.type != BodyType::kDynamic) continue;
            const Vec3& v = m.linear_velocity;
            total += 0.5f * m.mass * (v.x * v.x + v.y * v.y + v.z * v.z);
            const Vec3& w = m.angular_velocity;
            total += 0.5f * (m.inertia_tensor.x * w.x * w.x + m.inertia_tensor.y * w.y * w.y +
                             m.inertia_tensor.z * w.z * w.z);
            total += m.mass * g_mag * m.position.y;
        }
        return total;
    }

    auto raycast(const Vec3& origin, const Vec3& dir, f32 max_dist) const -> RaycastHit override {
        RaycastHit out{};
        Vec3 d = dir;
        f32 len = d.length();
        if (len < 1e-8f) return out;
        d = d / len;
        JPH::RRayCast ray(to_jph_r(origin), to_jph(d * max_dist));
        JPH::RayCastResult hit;
        if (physics_system_.GetNarrowPhaseQuery().CastRay(ray, hit)) {
            out.hit = true;
            out.distance = hit.mFraction * max_dist;
            out.point = from_jph_r(ray.GetPointOnRay(hit.mFraction));
            for (auto& [id, bid] : jolt_ids_) {
                if (bid == hit.mBodyID) { out.body_id = id; break; }
            }
        }
        return out;
    }

    auto drain_contacts() -> std::vector<ContactEvent> override {
        std::vector<ContactEvent> out;
        out.swap(contacts_);   // accumulated during step(); cleared on read
        return out;
    }

    // ── Body control ──────────────────────────────────────────────────────────
    void apply_force(u32 body_id, const Vec3& force) override {
        JPH::BodyID b = bid_of(body_id); if (b.IsInvalid()) return;
        physics_system_.GetBodyInterface().AddForce(b, to_jph(force));
    }
    void apply_force_at(u32 body_id, const Vec3& force, const Vec3& world_point) override {
        JPH::BodyID b = bid_of(body_id); if (b.IsInvalid()) return;
        physics_system_.GetBodyInterface().AddForce(b, to_jph(force), to_jph_r(world_point));
    }
    void apply_torque(u32 body_id, const Vec3& torque) override {
        JPH::BodyID b = bid_of(body_id); if (b.IsInvalid()) return;
        physics_system_.GetBodyInterface().AddTorque(b, to_jph(torque));
    }
    void apply_impulse(u32 body_id, const Vec3& impulse) override {
        JPH::BodyID b = bid_of(body_id); if (b.IsInvalid()) return;
        physics_system_.GetBodyInterface().AddImpulse(b, to_jph(impulse));
    }
    void apply_impulse_at(u32 body_id, const Vec3& impulse, const Vec3& world_point) override {
        JPH::BodyID b = bid_of(body_id); if (b.IsInvalid()) return;
        physics_system_.GetBodyInterface().AddImpulse(b, to_jph(impulse), to_jph_r(world_point));
    }
    void set_linear_velocity(u32 body_id, const Vec3& v) override {
        JPH::BodyID b = bid_of(body_id); if (b.IsInvalid()) return;
        physics_system_.GetBodyInterface().SetLinearVelocity(b, to_jph(v));
        if (auto* m = get_body(body_id)) m->linear_velocity = v;
    }
    void set_angular_velocity(u32 body_id, const Vec3& w) override {
        JPH::BodyID b = bid_of(body_id); if (b.IsInvalid()) return;
        physics_system_.GetBodyInterface().SetAngularVelocity(b, to_jph(w));
        if (auto* m = get_body(body_id)) m->angular_velocity = w;
    }
    void set_transform(u32 body_id, const Vec3& position, const okn::math::Quat& rotation) override {
        JPH::BodyID b = bid_of(body_id); if (b.IsInvalid()) return;
        physics_system_.GetBodyInterface().SetPositionAndRotation(
            b, to_jph_r(position), JPH::Quat(rotation.x, rotation.y, rotation.z, rotation.w),
            JPH::EActivation::Activate);
        if (auto* m = get_body(body_id)) { m->position = position; m->rotation = rotation; }
    }

    // ── Joints / constraints ──────────────────────────────────────────────────
    auto create_joint(const JointDesc& desc) -> u32 override {
        JPH::BodyID ba = bid_of(desc.body_a), bb = bid_of(desc.body_b);
        if (ba.IsInvalid() || bb.IsInvalid()) return 0;
        if (desc.disable_collision) group_filter_->disable_pair(desc.body_a, desc.body_b);

        const JPH::Vec3 anchor = to_jph(desc.anchor);
        const JPH::Vec3 axis = to_jph(desc.axis).NormalizedOr(JPH::Vec3::sAxisY());
        const JPH::Vec3 normal = axis.GetNormalizedPerpendicular();

        JPH::Ref<JPH::Constraint> constraint;
        {
            JPH::BodyID ids[2] = {ba, bb};
            JPH::BodyLockMultiWrite lock(physics_system_.GetBodyLockInterface(), ids, 2);
            JPH::Body* a = lock.GetBody(0);
            JPH::Body* b = lock.GetBody(1);
            if (!a || !b) return 0;

            switch (desc.type) {
            case JointType::kBall: {
                JPH::PointConstraintSettings s;
                s.mSpace = JPH::EConstraintSpace::WorldSpace;
                s.mPoint1 = s.mPoint2 = anchor;
                constraint = s.Create(*a, *b);
                break;
            }
            case JointType::kDistance: {
                JPH::DistanceConstraintSettings s;
                s.mSpace = JPH::EConstraintSpace::WorldSpace;
                s.mPoint1 = a->GetCenterOfMassPosition();
                s.mPoint2 = b->GetCenterOfMassPosition();
                if (desc.max_limit > desc.min_limit) { s.mMinDistance = desc.min_limit; s.mMaxDistance = desc.max_limit; }
                constraint = s.Create(*a, *b);
                break;
            }
            case JointType::kHinge: {
                JPH::HingeConstraintSettings s;
                s.mSpace = JPH::EConstraintSpace::WorldSpace;
                s.mPoint1 = s.mPoint2 = anchor;
                s.mHingeAxis1 = s.mHingeAxis2 = axis;
                s.mNormalAxis1 = s.mNormalAxis2 = normal;
                if (desc.max_limit > desc.min_limit) { s.mLimitsMin = desc.min_limit; s.mLimitsMax = desc.max_limit; }
                constraint = s.Create(*a, *b);
                break;
            }
            case JointType::kSlider: {
                JPH::SliderConstraintSettings s;
                s.mSpace = JPH::EConstraintSpace::WorldSpace;
                s.mPoint1 = s.mPoint2 = anchor;
                s.mSliderAxis1 = s.mSliderAxis2 = axis;
                s.mNormalAxis1 = s.mNormalAxis2 = normal;
                if (desc.max_limit > desc.min_limit) { s.mLimitsMin = desc.min_limit; s.mLimitsMax = desc.max_limit; }
                constraint = s.Create(*a, *b);
                break;
            }
            case JointType::kFixed:
            default: {
                JPH::FixedConstraintSettings s;
                s.mSpace = JPH::EConstraintSpace::WorldSpace;
                s.mAutoDetectPoint = true;  // lock at the current relative transform
                constraint = s.Create(*a, *b);
                break;
            }
            }
        }
        if (!constraint) return 0;
        physics_system_.AddConstraint(constraint);
        const u32 jid = next_joint_id_++;
        joints_[jid] = constraint;
        return jid;
    }

    void destroy_joint(u32 joint_id) override {
        auto it = joints_.find(joint_id);
        if (it == joints_.end()) return;
        physics_system_.RemoveConstraint(it->second.GetPtr());
        joints_.erase(it);
    }

    auto create_character(const CharacterDesc& desc) -> u32 override {
        JPH::Ref<JPH::CharacterVirtualSettings> settings = new JPH::CharacterVirtualSettings();
        if (desc.shape == CharacterShape::Box) {
            // Box half-extents: radius on X/Z, (half_height + radius) on Y, so the box
            // spans the same total height as the capsule and `position` is its center.
            settings->mShape = new JPH::BoxShape(
                JPH::Vec3(desc.radius, desc.half_height + desc.radius, desc.radius));
        } else {
            settings->mShape = new JPH::CapsuleShape(desc.half_height, desc.radius);
        }
        settings->mMaxSlopeAngle = desc.max_slope;
        settings->mUp = JPH::Vec3::sAxisY();
        JPH::Ref<JPH::CharacterVirtual> ch = new JPH::CharacterVirtual(
            settings, to_jph_r(desc.position), JPH::Quat::sIdentity(), &physics_system_);
        const u32 id = next_character_id_++;
        characters_[id] = CharacterEntry{ch, desc.step_height, desc.plane_2d};
        return id;
    }

    void destroy_character(u32 character_id) override { characters_.erase(character_id); }

    void character_move(u32 character_id, const Vec3& velocity, f32 dt) override {
        auto it = characters_.find(character_id);
        if (it == characters_.end()) return;
        JPH::CharacterVirtual* ch = it->second.ch.GetPtr();
        ch->SetLinearVelocity(to_jph(velocity));
        JPH::CharacterVirtual::ExtendedUpdateSettings up;
        up.mWalkStairsStepUp = JPH::Vec3(0.0f, it->second.step_height, 0.0f);
        const auto bp = physics_system_.GetDefaultBroadPhaseLayerFilter(Layers::kMoving);
        const auto of = physics_system_.GetDefaultLayerFilter(Layers::kMoving);
        ch->ExtendedUpdate(dt, physics_system_.GetGravity(), up, bp, of,
                           JPH::BodyFilter{}, JPH::ShapeFilter{}, temp_allocator_);
        if (it->second.plane_2d) {
            JPH::RVec3 p = ch->GetPosition();
            p.SetZ(0.0f);
            ch->SetPosition(p);
        }
    }

    [[nodiscard]] auto character_position(u32 character_id) const -> Vec3 override {
        auto it = characters_.find(character_id);
        return (it == characters_.end()) ? Vec3{} : from_jph_r(it->second.ch->GetPosition());
    }

    void character_set_position(u32 character_id, const Vec3& position) override {
        auto it = characters_.find(character_id);
        if (it != characters_.end()) { it->second.ch->SetPosition(to_jph_r(position)); }
    }

    [[nodiscard]] auto character_is_grounded(u32 character_id) const -> bool override {
        auto it = characters_.find(character_id);
        return it != characters_.end() &&
               it->second.ch->GetGroundState() == JPH::CharacterBase::EGroundState::OnGround;
    }

    [[nodiscard]] auto character_ground_normal(u32 character_id) const -> Vec3 override {
        auto it = characters_.find(character_id);
        return (it == characters_.end()) ? Vec3{} : from_jph(it->second.ch->GetGroundNormal());
    }

private:
    [[nodiscard]] auto bid_of(u32 id) const -> JPH::BodyID {
        auto it = jolt_ids_.find(id);
        return (it == jolt_ids_.end()) ? JPH::BodyID() : it->second;
    }

    static constexpr JPH::uint kMaxBodies = 10240;
    static constexpr JPH::uint kMaxBodyPairs = 65536;
    static constexpr JPH::uint kMaxContacts = 20480;

    JoltInitGuard init_guard_;  // MUST be the first member (registers Jolt allocator/types)
    JPH::TempAllocatorImpl temp_allocator_{64 * 1024 * 1024};
    JPH::JobSystemSingleThreaded job_system_{JPH::cMaxPhysicsJobs};
    BPLayerInterface bp_layer_interface_;
    ObjectVsBPFilter object_vs_bp_filter_;
    ObjectPairFilter object_pair_filter_;
    JPH::PhysicsSystem physics_system_;

    JPH::Ref<PairCollisionFilter> group_filter_;
    JoltContactListener contact_listener_;
    std::vector<ContactEvent> contacts_;
    std::unordered_set<u32> sensor_ids_;         // okn ids of sensor bodies (Stay/Exit gating)
    std::unordered_map<u32, u32> jph_reverse_;   // Jolt BodyID(index+seq) -> okn body id
    std::unordered_map<u32, JPH::BodyID> jolt_ids_;
    std::unordered_map<u32, RigidBody> mirrors_;
    std::unordered_map<u32, JPH::Ref<JPH::Constraint>> joints_;

    struct CharacterEntry {
        JPH::Ref<JPH::CharacterVirtual> ch;
        f32 step_height = 0.3f;
        bool plane_2d = false;
    };
    std::unordered_map<u32, CharacterEntry> characters_;
    u32 next_character_id_ = 1;
    u32 next_id_ = 0;
    u32 next_joint_id_ = 1;  // 0 is reserved for "failed"
    bool needs_optimize_ = false;
};

} // namespace

auto make_jolt_physics_world() -> std::unique_ptr<IPhysicsWorld> {
    return std::make_unique<JoltPhysicsWorld>();
}

} // namespace okn::physics
