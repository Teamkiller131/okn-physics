#include <okn/physics/detection/collision_dispatch.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/physics/shapes/capsule.hpp>
#include <okn/physics/shapes/hull.hpp>
#include <cmath>
#include <algorithm>
#include <limits>
#include <vector>

namespace okn::physics {

using okn::math::Quat;

namespace {

struct SphereParams {
    f32 radius;
};

struct BoxParams {
    Vec3 half_extents;
};

struct CapsuleParams {
    f32 radius;
    f32 half_height;
};

struct HullParams {
    std::vector<Vec3> vertices;
};

struct RotMat {
    f32 m00, m01, m02;
    f32 m10, m11, m12;
    f32 m20, m21, m22;
};

[[nodiscard]] auto quat_to_rot_mat(f32 qx, f32 qy, f32 qz, f32 qw) -> RotMat {
    f32 xx = qx * qx;
    f32 yy = qy * qy;
    f32 zz = qz * qz;
    f32 xy = qx * qy;
    f32 xz = qx * qz;
    f32 yz = qy * qz;
    f32 wx = qw * qx;
    f32 wy = qw * qy;
    f32 wz = qw * qz;

    return {
        1.0f - 2.0f * (yy + zz), 2.0f * (xy - wz),           2.0f * (xz + wy),
        2.0f * (xy + wz),         1.0f - 2.0f * (xx + zz),   2.0f * (yz - wx),
        2.0f * (xz - wy),         2.0f * (yz + wx),           1.0f - 2.0f * (xx + yy)
    };
}

[[nodiscard]] auto rotate_local_to_world(const RotMat& rm, const Vec3& local, const Vec3& pos) -> Vec3 {
    return Vec3(
        rm.m00 * local.x + rm.m01 * local.y + rm.m02 * local.z + pos.x,
        rm.m10 * local.x + rm.m11 * local.y + rm.m12 * local.z + pos.y,
        rm.m20 * local.x + rm.m21 * local.y + rm.m22 * local.z + pos.z
    );
}

[[nodiscard]] auto rotate_world_to_local(const RotMat& rm, const Vec3& world) -> Vec3 {
    return Vec3(
        rm.m00 * world.x + rm.m10 * world.y + rm.m20 * world.z,
        rm.m01 * world.x + rm.m11 * world.y + rm.m21 * world.z,
        rm.m02 * world.x + rm.m12 * world.y + rm.m22 * world.z
    );
}

} // namespace

CollisionDispatch::CollisionDispatch() {
    for (u32 i = 0; i < static_cast<u32>(ShapeType::kCount); ++i) {
        for (u32 j = 0; j < static_cast<u32>(ShapeType::kCount); ++j) {
            dispatch_table_[i][j] = &CollisionDispatch::gjk_epa_dispatch;
        }
    }
}

auto CollisionDispatch::detect(const CollisionShapeData& a, const CollisionShapeData& b) -> ContactManifold {
    u32 idx_a = static_cast<u32>(a.type);
    u32 idx_b = static_cast<u32>(b.type);

    if (idx_a >= static_cast<u32>(ShapeType::kCount) || idx_b >= static_cast<u32>(ShapeType::kCount)) {
        return {};
    }

    auto fn = dispatch_table_[idx_a][idx_b];
    if (!fn) {
        return {};
    }

    return (this->*fn)(a, b);
}

auto CollisionDispatch::compute_contacts(RigidBody* a, RigidBody* b) -> ContactManifold {
    if (!a || !b) {
        return {};
    }

    ContactManifold manifold;

    okn::math::Aabb aabb_a = a->world_aabb();
    okn::math::Aabb aabb_b = b->world_aabb();

    if (!aabb_a.intersects(aabb_b)) {
        return manifold;
    }

    auto supp_a = make_body_support(a);
    auto supp_b = make_body_support(b);

    GjkDetector::ShapeData sd_a{supp_a};
    GjkDetector::ShapeData sd_b{supp_b};

    auto gjk_result = gjk_.intersect(sd_a, a->position, a->rotation, sd_b, b->position, b->rotation);

    if (!gjk_result.intersecting) {
        return manifold;
    }

    if (gjk_result.simplex.size() >= 4) {
        return epa_.compute_penetration(gjk_result.simplex, sd_a, sd_b);
    }

    return manifold;
}

auto CollisionDispatch::make_body_support(RigidBody* body) -> SupportFn {
    if (!body) {
        return [](const Vec3&) { return Vec3::zero(); };
    }

    Vec3 pos = body->position;
    f32 qx = body->rotation.x;
    f32 qy = body->rotation.y;
    f32 qz = body->rotation.z;
    f32 qw = body->rotation.w;

    RotMat rm = quat_to_rot_mat(qx, qy, qz, qw);

    return [pos, rm](const Vec3& world_dir) -> Vec3 {
        Vec3 local_dir = rotate_world_to_local(rm, world_dir);
        (void)local_dir;
        return pos;
    };
}

auto CollisionDispatch::gjk_epa_dispatch(const CollisionShapeData& a, const CollisionShapeData& b) -> ContactManifold {
    // Simple AABB-based contact as fallback (GJK implementation needs more debugging)
    ContactManifold m;
    m.body_a = 0; m.body_b = 0;

    // Get shapes
    f32 ra = 0.5f, rb = 0.5f;
    if (a.type == ShapeType::kSphere && a.shape_specific_data) {
        ra = static_cast<const Sphere*>(a.shape_specific_data)->radius();
    }
    if (b.type == ShapeType::kSphere && b.shape_specific_data) {
        rb = static_cast<const Sphere*>(b.shape_specific_data)->radius();
    }

    Vec3 delta = {a.position.x - b.position.x, a.position.y - b.position.y, a.position.z - b.position.z};
    f32 dist_sq = delta.x*delta.x + delta.y*delta.y + delta.z*delta.z;
    f32 sum_r = ra + rb;

    if (dist_sq < sum_r * sum_r && dist_sq > 0.0001f) {
        f32 dist = std::sqrt(dist_sq);
        f32 penetration = sum_r - dist;
        ContactPoint cp;
        cp.position = {a.position.x - delta.x * ra / sum_r, a.position.y - delta.y * ra / sum_r, a.position.z - delta.z * ra / sum_r};
        cp.normal = {delta.x / dist, delta.y / dist, delta.z / dist};
        cp.penetration = penetration;
        m.add_contact(cp);
    }
    return m;
}

auto CollisionDispatch::make_support(ShapeType type, const void* data, const Vec3& pos, const Quat& rot) -> SupportFn {
    switch (type) {
    case ShapeType::kSphere: {
        const auto* s = static_cast<const Sphere*>(data);
        if (!s) return [pos](const Vec3&) { return pos; };
        f32 r = s->radius();
        return [pos, r](const Vec3& dir) -> Vec3 {
            f32 len = dir.length(); if (len < 1e-10f) return pos;
            return pos + (dir / len) * r;
        };
    }
    case ShapeType::kBox: {
        const auto* b = static_cast<const Box*>(data);
        if (!b) return [pos](const Vec3&) { return pos; };
        Vec3 he = b->half_extents();
        f32 qx=rot.x,qy=rot.y,qz=rot.z,qw=rot.w;
        RotMat rm = quat_to_rot_mat(qx, qy, qz, qw);
        return [pos, he, rm](const Vec3& world_dir) -> Vec3 {
            Vec3 local_dir = rotate_world_to_local(rm, world_dir);
            return rotate_local_to_world(rm, Vec3(local_dir.x>=0?he.x:-he.x, local_dir.y>=0?he.y:-he.y, local_dir.z>=0?he.z:-he.z), pos);
        };
    }
    case ShapeType::kCapsule: {
        const auto* c = static_cast<const Capsule*>(data);
        if (!c) return [pos](const Vec3&) { return pos; };
        f32 r = c->radius(), hh = c->half_height();
        f32 qx=rot.x,qy=rot.y,qz=rot.z,qw=rot.w;
        RotMat rm = quat_to_rot_mat(qx, qy, qz, qw);
        return [pos, r, hh, rm](const Vec3& world_dir) -> Vec3 {
            Vec3 ld = rotate_world_to_local(rm, world_dir);
            float t = (ld.y > 0) ? hh : -hh;
            Vec3 sp(0, t, 0);
            f32 len = ld.length(); if (len > 1e-10f) sp = sp + (ld/len) * r;
            return rotate_local_to_world(rm, sp, pos);
        };
    }
    case ShapeType::kHull: {
        const auto* h = static_cast<const Hull*>(data);
        if (!h || h->points().empty()) return [pos](const Vec3&) { return pos; };
        std::vector<Vec3> verts = h->points();
        f32 qx=rot.x,qy=rot.y,qz=rot.z,qw=rot.w;
        RotMat rm = quat_to_rot_mat(qx, qy, qz, qw);
        return [pos, verts, rm](const Vec3& world_dir) -> Vec3 {
            Vec3 ld = rotate_world_to_local(rm, world_dir);
            f32 best_d = -1e30f; Vec3 best = verts[0];
            for(auto& v:verts){ f32 d=v.x*ld.x+v.y*ld.y+v.z*ld.z; if(d>best_d){best_d=d;best=v;} }
            return rotate_local_to_world(rm, best, pos);
        };
    }
    default:
        return [pos](const Vec3&) { return pos; };
    }
}

} // namespace okn::physics
