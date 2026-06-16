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

#include <cmath>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <unordered_map>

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
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/Collision/CastResult.h>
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
        return JPH::Ref<JPH::Shape>(new JPH::SphereShape(0.5f));
    }
    default:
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
        physics_system_.Init(kMaxBodies, 0, kMaxBodyPairs, kMaxContacts,
                             bp_layer_interface_, object_vs_bp_filter_, object_pair_filter_);
        physics_system_.SetGravity(JPH::Vec3(0.0f, -9.81f, 0.0f));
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

        JPH::BodyID bid = bi.CreateAndAddBody(settings, is_static ? JPH::EActivation::DontActivate
                                                                  : JPH::EActivation::Activate);
        const u32 id = next_id_++;
        jolt_ids_[id] = bid;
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
        bi.RemoveBody(it->second);
        bi.DestroyBody(it->second);
        jolt_ids_.erase(it);
        mirrors_.erase(body_id);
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

private:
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

    std::unordered_map<u32, JPH::BodyID> jolt_ids_;
    std::unordered_map<u32, RigidBody> mirrors_;
    u32 next_id_ = 0;
    bool needs_optimize_ = false;
};

} // namespace

auto make_jolt_physics_world() -> std::unique_ptr<IPhysicsWorld> {
    return std::make_unique<JoltPhysicsWorld>();
}

} // namespace okn::physics
