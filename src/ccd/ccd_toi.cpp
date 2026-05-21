#include <okn/physics/ccd/ccd_toi.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/shapes/box.hpp>
#include <algorithm>
#include <cmath>

namespace okn::physics {

namespace {
auto box_distance(const Vec3& pa, const Vec3& he_a, const Vec3& pb, const Vec3& he_b) -> f32 {
    f32 dx = std::max(0.0f, std::abs(pa.x-pb.x)-he_a.x-he_b.x);
    f32 dy = std::max(0.0f, std::abs(pa.y-pb.y)-he_a.y-he_b.y);
    f32 dz = std::max(0.0f, std::abs(pa.z-pb.z)-he_a.z-he_b.z);
    return std::sqrt(dx*dx+dy*dy+dz*dz);
}

auto shape_distance(const ICollisionShape* sa, const Vec3& pa,
                    const ICollisionShape* sb, const Vec3& pb) -> f32 {
    if (!sa || !sb) return 1e30f;
    auto ta = static_cast<ShapeType>(sa->type_id());
    auto tb = static_cast<ShapeType>(sb->type_id());

    if (ta==ShapeType::kSphere && tb==ShapeType::kSphere) {
        auto* a=static_cast<const Sphere*>(sa); auto* b=static_cast<const Sphere*>(sb);
        f32 d=std::sqrt((pa.x-pb.x)*(pa.x-pb.x)+(pa.y-pb.y)*(pa.y-pb.y)+(pa.z-pb.z)*(pa.z-pb.z));
        return d-a->radius()-b->radius();
    }
    if (ta==ShapeType::kSphere && tb==ShapeType::kBox) {
        auto* s=static_cast<const Sphere*>(sa); auto* bx=static_cast<const Box*>(sb);
        Vec3 he=bx->half_extents(); Vec3 d={pa.x-pb.x,pa.y-pb.y,pa.z-pb.z};
        f32 cx=d.x;if(cx<-he.x)cx=-he.x;else if(cx>he.x)cx=he.x;
        f32 cy=d.y;if(cy<-he.y)cy=-he.y;else if(cy>he.y)cy=he.y;
        f32 cz=d.z;if(cz<-he.z)cz=-he.z;else if(cz>he.z)cz=he.z;
        f32 d2=(pa.x-pb.x-cx)*(pa.x-pb.x-cx)+(pa.y-pb.y-cy)*(pa.y-pb.y-cy)+(pa.z-pb.z-cz)*(pa.z-pb.z-cz);
        return std::sqrt(d2)-s->radius();
    }
    if (ta==ShapeType::kBox && tb==ShapeType::kSphere)
        return shape_distance(sb,pb,sa,pa);

    if (ta==ShapeType::kBox && tb==ShapeType::kBox) {
        // Use AABB distance — works for any rotation since world_aabb handles it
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
    // Generic AABB distance
    auto aa=sa->aabb();auto ab=sb->aabb();
    Vec3 wamin={aa.min.x+pa.x,aa.min.y+pa.y,aa.min.z+pa.z};
    Vec3 wamax={aa.max.x+pa.x,aa.max.y+pa.y,aa.max.z+pa.z};
    Vec3 wbmin={ab.min.x+pb.x,ab.min.y+pb.y,ab.min.z+pb.z};
    Vec3 wbmax={ab.max.x+pb.x,ab.max.y+pb.y,ab.max.z+pb.z};
    f32 dx=std::max(0.0f,std::max(wamin.x-wbmax.x,wbmin.x-wamax.x));
    f32 dy=std::max(0.0f,std::max(wamin.y-wbmax.y,wbmin.y-wamax.y));
    f32 dz=std::max(0.0f,std::max(wamin.z-wbmax.z,wbmin.z-wamax.z));
    return std::sqrt(dx*dx+dy*dy+dz*dz);
}
} // namespace

CcdToi::CcdToi(const CcdConfig& c) : config_(c) {}
CcdToi::~CcdToi() = default;

auto CcdToi::compute(const ICollisionShape& sa, const Vec3& pa, const Vec3& va,
                     const ICollisionShape& sb, const Vec3& pb, const Vec3& vb) -> CcdToiResult {
    if (config_.mode==CcdMode::kNone) return {1,{0,1,0},{0,0,0},false};
    Vec3 rv={vb.x-va.x,vb.y-va.y,vb.z-va.z};
    f32 rs=std::sqrt(rv.x*rv.x+rv.y*rv.y+rv.z*rv.z);
    if (rs<1e-8f) return {1,{0,1,0},{0,0,0},false};

    f32 toi=0; const f32 eps=config_.toi_epsilon;
    for (u32 i=0;i<config_.max_iterations;i++) {
        Vec3 ca={pa.x+va.x*toi,pa.y+va.y*toi,pa.z+va.z*toi};
        Vec3 cb={pb.x+vb.x*toi,pb.y+vb.y*toi,pb.z+vb.z*toi};
        f32 d=shape_distance(&sa,ca,&sb,cb);
        if (d<=eps) {
            CcdToiResult r; r.toi=toi; r.hit=true; r.hit_point=ca; r.hit_normal={0,1,0}; // use vertical normal for bounce
            return r;
        }
        f32 dt=(d-eps*0.5f)/rs; if(dt<=0) dt=eps/rs;
        toi+=dt; if(toi>=1) break;
    }
    return {1,{0,1,0},{0,0,0},false};
}

auto CcdToi::iterative_advance(const ICollisionShape& sa, Vec3& ca, const Vec3& va,
                                const ICollisionShape& sb, Vec3& cb, const Vec3& vb, f32) -> CcdToiResult {
    return compute(sa,ca,va,sb,cb,vb);
}

} // namespace okn::physics