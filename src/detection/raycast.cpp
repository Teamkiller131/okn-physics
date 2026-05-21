#include <okn/physics/detection/raycast.hpp>
#include <cmath>

namespace okn::physics {
using okn::math::Vec3;
using okn::math::f32;

namespace {
struct RotMat { f32 m00,m01,m02,m10,m11,m12,m20,m21,m22; };

auto quat_to_rm(f32 qx, f32 qy, f32 qz, f32 qw) -> RotMat {
    f32 xx=qx*qx,yy=qy*qy,zz=qz*qz;
    f32 xy=qx*qy,xz=qx*qz,yz=qy*qz,wx=qw*qx,wy=qw*qy,wz=qw*qz;
    return {1-2*(yy+zz), 2*(xy-wz), 2*(xz+wy),
            2*(xy+wz), 1-2*(xx+zz), 2*(yz-wx),
            2*(xz-wy), 2*(yz+wx), 1-2*(xx+yy)};
}
auto rm_mul(const RotMat& rm, const Vec3& v) -> Vec3 {
    return {rm.m00*v.x+rm.m01*v.y+rm.m02*v.z,
            rm.m10*v.x+rm.m11*v.y+rm.m12*v.z,
            rm.m20*v.x+rm.m21*v.y+rm.m22*v.z};
}
auto rm_mul_t(const RotMat& rm, const Vec3& v) -> Vec3 {
    return {rm.m00*v.x+rm.m10*v.y+rm.m20*v.z,
            rm.m01*v.x+rm.m11*v.y+rm.m21*v.z,
            rm.m02*v.x+rm.m12*v.y+rm.m22*v.z};
}
}

auto raycast_box(const Vec3& origin, const Vec3& dir, const Vec3& center,
                 const Vec3& he, f32 qx, f32 qy, f32 qz, f32 qw) -> RaycastHit {
    if (qx==0&&qy==0&&qz==0) {
        Vec3 mn={center.x-he.x,center.y-he.y,center.z-he.z};
        Vec3 mx={center.x+he.x,center.y+he.y,center.z+he.z};
        return raycast_aabb(origin,dir,mn,mx);
    }
    RotMat rm=quat_to_rm(qx,qy,qz,qw);
    Vec3 lo = rm_mul_t(rm, {origin.x-center.x,origin.y-center.y,origin.z-center.z});
    Vec3 ld = rm_mul_t(rm, dir);
    Vec3 mn={-he.x,-he.y,-he.z};
    Vec3 mx={he.x,he.y,he.z};
    auto hit = raycast_aabb(lo,ld,mn,mx);
    if (!hit.hit) return hit;
    Vec3 lp = rm_mul(rm, hit.point);
    hit.point = {center.x+lp.x, center.y+lp.y, center.z+lp.z};
    hit.normal = rm_mul(rm, hit.normal);
    return hit;
}

auto raycast_capsule(const Vec3& origin, const Vec3& dir, const Vec3& center,
                     f32 radius, f32 hh) -> RaycastHit {
    // Capsule body: infinite cylinder along Y, clipped to [-hh, hh]
    Vec3 ro={origin.x-center.x,origin.y-center.y,origin.z-center.z};
    f32 a=dir.x*dir.x+dir.z*dir.z;
    f32 b=2*(ro.x*dir.x+ro.z*dir.z);
    f32 c=ro.x*ro.x+ro.z*ro.z-radius*radius;
    RaycastHit best{}; best.distance=1e30f;

    if (a>1e-10f) {
        f32 disc=b*b-4*a*c;
        if (disc>=0) {
            f32 sq=std::sqrt(disc);
            f32 t0=(-b-sq)/(2*a), t1=(-b+sq)/(2*a);
            for (int i=0;i<2;i++) {
                f32 t=(i==0)?t0:t1;
                if (t<0) continue;
                f32 y=ro.y+t*dir.y;
                if (y>=-hh&&y<=hh&&t<best.distance) {
                    best.hit=true; best.distance=t;
                    best.point={origin.x+dir.x*t,origin.y+dir.y*t,origin.z+dir.z*t};
                    Vec3 hp={best.point.x-center.x,best.point.y-center.y,best.point.z-center.z};
                    best.normal={hp.x/radius,0,hp.z/radius};
                }
            }
        }
    }
    // Endcap hemispheres
    Vec3 caps[2]={{center.x,center.y-hh,center.z},{center.x,center.y+hh,center.z}};
    for (int ci=0;ci<2;ci++) {
        auto h=raycast_sphere(origin,dir,caps[ci],radius);
        if (h.hit&&h.distance<best.distance) best=h;
    }
    return best;
}

auto raycast_cylinder(const Vec3& origin, const Vec3& dir, const Vec3& center,
                      f32 radius, f32 hh) -> RaycastHit {
    Vec3 ro={origin.x-center.x,origin.y-center.y,origin.z-center.z};
    f32 a=dir.x*dir.x+dir.z*dir.z;
    f32 b=2*(ro.x*dir.x+ro.z*dir.z);
    f32 c=ro.x*ro.x+ro.z*ro.z-radius*radius;
    RaycastHit best{}; best.distance=1e30f;

    if (a>1e-10f) {
        f32 disc=b*b-4*a*c;
        if (disc>=0) {
            f32 sq=std::sqrt(disc);
            f32 t0=(-b-sq)/(2*a), t1=(-b+sq)/(2*a);
            for (int i=0;i<2;i++) {
                f32 t=(i==0)?t0:t1;
                if (t<0) continue;
                f32 y=ro.y+t*dir.y;
                if (y>=-hh&&y<=hh&&t<best.distance) {
                    best.hit=true; best.distance=t;
                    best.point={origin.x+dir.x*t,origin.y+dir.y*t,origin.z+dir.z*t};
                    Vec3 hp={best.point.x-center.x,best.point.y-center.y,best.point.z-center.z};
                    best.normal={hp.x/radius,0,hp.z/radius};
                }
            }
        }
    }
    // Endcaps: planes at y = +/- hh
    if (std::abs(dir.y)>1e-10f) {
        for (int sign=-1;sign<=1;sign+=2) {
            f32 cy=sign*hh;
            f32 t=(cy-ro.y)/dir.y;
            if (t<0) continue;
            f32 px=ro.x+t*dir.x, pz=ro.z+t*dir.z;
            if (px*px+pz*pz<=radius*radius && t<best.distance) {
                best.hit=true; best.distance=t;
                best.point={origin.x+dir.x*t,origin.y+dir.y*t,origin.z+dir.z*t};
                best.normal={0,(f32)sign,0};
            }
        }
    }
    return best;
}

} // namespace okn::physics