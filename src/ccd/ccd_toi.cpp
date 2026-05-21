#include <okn/physics/ccd/ccd_toi.hpp>
#include <okn/physics/detection/gjk.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/physics/shapes/capsule.hpp>

#include <algorithm>
#include <cmath>

namespace okn::physics {

namespace {
// Compute minimum distance between two shapes at given positions.
// Returns distance — how far they are from contact (negative if penetrating).
auto shape_distance(const ICollisionShape* sa, const Vec3& pa,
                    const ICollisionShape* sb, const Vec3& pb) -> f32 {
    if (!sa || !sb) return 1e30f;
    auto ta = static_cast<ShapeType>(sa->type_id());
    auto tb = static_cast<ShapeType>(sb->type_id());

    // Sphere-Sphere
    if (ta==ShapeType::kSphere && tb==ShapeType::kSphere) {
        auto* a = static_cast<const Sphere*>(sa);
        auto* b = static_cast<const Sphere*>(sb);
        f32 dx=pa.x-pb.x, dy=pa.y-pb.y, dz=pa.z-pb.z;
        f32 dist = std::sqrt(dx*dx+dy*dy+dz*dz);
        return dist - a->radius() - b->radius();
    }
    // Sphere-Box (closest point on box to sphere center)
    if (ta==ShapeType::kSphere && tb==ShapeType::kBox) {
        auto* s = static_cast<const Sphere*>(sa);
        auto* bx = static_cast<const Box*>(sb);
        Vec3 he = bx->half_extents();
        Vec3 d = {pa.x-pb.x, pa.y-pb.y, pa.z-pb.z};
        f32 cx = d.x; if(cx<-he.x)cx=-he.x; else if(cx>he.x)cx=he.x;
        f32 cy = d.y; if(cy<-he.y)cy=-he.y; else if(cy>he.y)cy=he.y;
        f32 cz = d.z; if(cz<-he.z)cz=-he.z; else if(cz>he.z)cz=he.z;
        Vec3 cp = {pb.x+cx, pb.y+cy, pb.z+cz};
        f32 dx2=pa.x-cp.x, dy2=pa.y-cp.y, dz2=pa.z-cp.z;
        return std::sqrt(dx2*dx2+dy2*dy2+dz2*dz2) - s->radius();
    }
    // Box-Sphere (swap)
    if (ta==ShapeType::kBox && tb==ShapeType::kSphere) {
        return shape_distance(sb, pb, sa, pa);
    }
    // Generic: use AABB distance
    auto aa = sa->aabb(); auto ab = sb->aabb();
    Vec3 wa_min={aa.min.x+pa.x, aa.min.y+pa.y, aa.min.z+pa.z};
    Vec3 wa_max={aa.max.x+pa.x, aa.max.y+pa.y, aa.max.z+pa.z};
    Vec3 wb_min={ab.min.x+pb.x, ab.min.y+pb.y, ab.min.z+pb.z};
    Vec3 wb_max={ab.max.x+pb.x, ab.max.y+pb.y, ab.max.z+pb.z};
    f32 dx = std::max(0.0f, std::max(wa_min.x-wb_max.x, wb_min.x-wa_max.x));
    f32 dy = std::max(0.0f, std::max(wa_min.y-wb_max.y, wb_min.y-wa_max.y));
    f32 dz = std::max(0.0f, std::max(wa_min.z-wb_max.z, wb_min.z-wa_max.z));
    return std::sqrt(dx*dx+dy*dy+dz*dz);
}
} // namespace

CcdToi::CcdToi(const CcdConfig& config) : config_(config) {}
CcdToi::~CcdToi() = default;

auto CcdToi::compute(const ICollisionShape& shape_a, const Vec3& pos_a, const Vec3& vel_a,
                     const ICollisionShape& shape_b, const Vec3& pos_b, const Vec3& vel_b) -> CcdToiResult {
    if (config_.mode == CcdMode::kNone) {
        return {1.0f, {0,1,0}, {0,0,0}, false};
    }

    // Relative velocity
    Vec3 rel_v = {vel_b.x-vel_a.x, vel_b.y-vel_a.y, vel_b.z-vel_a.z};
    f32 rel_speed = std::sqrt(rel_v.x*rel_v.x+rel_v.y*rel_v.y+rel_v.z*rel_v.z);
    if (rel_speed < 1e-8f) return {1.0f, {0,1,0}, {0,0,0}, false};

    f32 toi = 0.0f;
    const f32 eps = config_.toi_epsilon;

    for (u32 iter = 0; iter < config_.max_iterations; ++iter) {
        Vec3 ca = {pos_a.x+vel_a.x*toi, pos_a.y+vel_a.y*toi, pos_a.z+vel_a.z*toi};
        Vec3 cb = {pos_b.x+vel_b.x*toi, pos_b.y+vel_b.y*toi, pos_b.z+vel_b.z*toi};

        f32 dist = shape_distance(&shape_a, ca, &shape_b, cb);

        if (dist <= eps) {
            CcdToiResult r; r.toi = toi; r.hit = true;
            r.hit_point = ca; r.hit_normal = {0,1,0};
            if (dist > 0.001f || rel_speed < 1e-8f) {
                Vec3 sep = {cb.x-ca.x, cb.y-ca.y, cb.z-ca.z};
                f32 sl = std::sqrt(sep.x*sep.x+sep.y*sep.y+sep.z*sep.z);
                if (sl > 1e-8f) r.hit_normal = {sep.x/sl, sep.y/sl, sep.z/sl};
            }
            return r;
        }

        // Conservative advancement: move forward by dist/rel_speed
        f32 dt = (dist - eps * 0.5f) / rel_speed;
        if (dt <= 0) dt = eps / rel_speed;
        toi += dt;
        if (toi >= 1.0f) break;
    }
    return {1.0f, {0,1,0}, {0,0,0}, false};
}

auto CcdToi::iterative_advance(const ICollisionShape& shape_a, Vec3& cur_a, const Vec3& vel_a,
                                const ICollisionShape& shape_b, Vec3& cur_b, const Vec3& vel_b,
                                f32 /*start_toi*/) -> CcdToiResult {
    return compute(shape_a, cur_a, vel_a, shape_b, cur_b, vel_b);
}

} // namespace okn::physics
