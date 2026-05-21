#pragma once

#include <okn/math/common/types.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <okn/math/geometry/aabb.hpp>
#include <array>
#include <cmath>

namespace okn::physics {

struct RaycastHit {
    okn::math::Vec3 point;
    okn::math::Vec3 normal;
    okn::math::f32 distance;
    okn::math::u32 body_id;
    bool hit = false;
};

// ── Sphere ─────────────────────────────────────────────────
[[nodiscard]] inline auto raycast_sphere(const okn::math::Vec3& origin, const okn::math::Vec3& dir,
                                          const okn::math::Vec3& center, okn::math::f32 radius) -> RaycastHit {
    using okn::math::Vec3; using okn::math::f32;
    RaycastHit result{};
    Vec3 oc = {origin.x-center.x, origin.y-center.y, origin.z-center.z};
    f32 a = dir.x*dir.x+dir.y*dir.y+dir.z*dir.z;
    f32 b = 2.0f*(oc.x*dir.x+oc.y*dir.y+oc.z*dir.z);
    f32 c = oc.x*oc.x+oc.y*oc.y+oc.z*oc.z - radius*radius;
    f32 disc = b*b - 4.0f*a*c;
    if(disc<0)return result;
    f32 sq=std::sqrt(disc); f32 t0=(-b-sq)/(2*a), t1=(-b+sq)/(2*a);
    f32 t=(t0>=0)?t0:(t1>=0?t1:-1);
    if(t<0)return result;
    result.hit=true;result.distance=t;
    result.point={origin.x+dir.x*t,origin.y+dir.y*t,origin.z+dir.z*t};
    result.normal={(result.point.x-center.x)/radius,(result.point.y-center.y)/radius,(result.point.z-center.z)/radius};
    return result;
}

// ── AABB ───────────────────────────────────────────────────
[[nodiscard]] inline auto raycast_aabb(const okn::math::Vec3& origin, const okn::math::Vec3& dir,
                                        const okn::math::Vec3& aabb_min, const okn::math::Vec3& aabb_max) -> RaycastHit {
    using okn::math::Vec3; using okn::math::f32;
    RaycastHit result{};
    f32 tmin=0,tmax=1e30f;
    std::array<f32,3> o={origin.x,origin.y,origin.z},d={dir.x,dir.y,dir.z};
    std::array<f32,3> mn={aabb_min.x,aabb_min.y,aabb_min.z},mx={aabb_max.x,aabb_max.y,aabb_max.z};
    for(int i=0;i<3;i++){
        if(std::abs(d[i])<1e-8f){if(o[i]<mn[i]||o[i]>mx[i])return result;}
        else{f32 inv=1/d[i];f32 t1=(mn[i]-o[i])*inv,t2=(mx[i]-o[i])*inv;if(t1>t2)std::swap(t1,t2);tmin=std::max(tmin,t1);tmax=std::min(tmax,t2);if(tmin>tmax)return result;}
    }
    result.hit=true;result.distance=tmin;
    result.point={origin.x+dir.x*tmin,origin.y+dir.y*tmin,origin.z+dir.z*tmin};
    Vec3 c={(aabb_min.x+aabb_max.x)*0.5f,(aabb_min.y+aabb_max.y)*0.5f,(aabb_min.z+aabb_max.z)*0.5f};
    Vec3 e={(aabb_max.x-aabb_min.x)*0.5f,(aabb_max.y-aabb_min.y)*0.5f,(aabb_max.z-aabb_min.z)*0.5f};
    Vec3 lp={result.point.x-c.x,result.point.y-c.y,result.point.z-c.z};
    Vec3 al={std::abs(lp.x),std::abs(lp.y),std::abs(lp.z)};
    Vec3 fd={e.x-al.x,e.y-al.y,e.z-al.z};
    if(fd.x<=fd.y&&fd.x<=fd.z)result.normal={lp.x>0?1.f:-1.f,0,0};
    else if(fd.y<=fd.x&&fd.y<=fd.z)result.normal={0,lp.y>0?1.f:-1.f,0};
    else result.normal={0,0,lp.z>0?1.f:-1.f};
    return result;
}

// ── Capsule (sphere-swept line segment) ────────────────────
// Capsule axis: from (0,-hh,0) to (0,+hh,0) in local space
[[nodiscard]] auto raycast_capsule(const okn::math::Vec3& origin, const okn::math::Vec3& dir,
                                    const okn::math::Vec3& center, okn::math::f32 radius, okn::math::f32 half_height) -> RaycastHit;

// ── Cylinder (infinite tube + capped ends) ─────────────────
[[nodiscard]] auto raycast_cylinder(const okn::math::Vec3& origin, const okn::math::Vec3& dir,
                                     const okn::math::Vec3& center, okn::math::f32 radius, okn::math::f32 half_height) -> RaycastHit;

// ── Box with rotation ──────────────────────────────────────
[[nodiscard]] auto raycast_box(const okn::math::Vec3& origin, const okn::math::Vec3& dir,
                                const okn::math::Vec3& center, const okn::math::Vec3& half_extents,
                                okn::math::f32 qx, okn::math::f32 qy, okn::math::f32 qz, okn::math::f32 qw) -> RaycastHit;

} // namespace okn::physics
