#include <okn/physics/detection/collision_dispatch.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/physics/shapes/capsule.hpp>
#include <okn/physics/shapes/hull.hpp>
#include <okn/physics/shapes/cylinder.hpp>
#include <okn/physics/shapes/cone.hpp>
#include <okn/physics/shapes/mesh.hpp>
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

// ── OBB vs OBB clip-based contact generation (Erin Catto / Box2D style) ──
// Replaces the old AABB-only box_vs_box that ignored rotation and emitted a
// single contact at body A's center of mass (zero torque arm → boxes could
// never rest or stack). This produces a real multi-point manifold.

// Column i of a rotation matrix = the box's local axis i expressed in world.
[[nodiscard]] auto obb_axis(const RotMat& r, int i) -> Vec3 {
    if (i == 0) return Vec3(r.m00, r.m10, r.m20);
    if (i == 1) return Vec3(r.m01, r.m11, r.m21);
    return Vec3(r.m02, r.m12, r.m22);
}

[[nodiscard]] auto he_at(const Vec3& he, int i) -> f32 {
    return (i == 0) ? he.x : ((i == 1) ? he.y : he.z);
}

// Penetration of two OBBs along unit world axis L. Negative => separated.
[[nodiscard]] auto obb_axis_penetration(const Vec3& L, const Vec3& t,
                                        const Vec3& ha, const RotMat& ra,
                                        const Vec3& hb, const RotMat& rb) -> f32 {
    f32 r_a = std::abs(Vec3::dot(obb_axis(ra, 0), L)) * ha.x
            + std::abs(Vec3::dot(obb_axis(ra, 1), L)) * ha.y
            + std::abs(Vec3::dot(obb_axis(ra, 2), L)) * ha.z;
    f32 r_b = std::abs(Vec3::dot(obb_axis(rb, 0), L)) * hb.x
            + std::abs(Vec3::dot(obb_axis(rb, 1), L)) * hb.y
            + std::abs(Vec3::dot(obb_axis(rb, 2), L)) * hb.z;
    f32 dist = std::abs(Vec3::dot(t, L));
    return (r_a + r_b) - dist;
}

// Emits up to 4 contacts with normal pointing from A toward B. Returns overlap.
auto obb_obb_contacts(const Vec3& pa, const RotMat& ra, const Vec3& ha,
                      const Vec3& pb, const RotMat& rb, const Vec3& hb,
                      ContactManifold& m) -> bool {
    const Vec3 t = pb - pa;  // A -> B

    // SAT: 6 face axes (track minimum-penetration face).
    f32 face_pen = 1e30f; Vec3 face_axis{}; int face_ref = 0;  // 0 = A, 1 = B
    for (int i = 0; i < 3; ++i) {
        Vec3 L = obb_axis(ra, i);
        f32 p = obb_axis_penetration(L, t, ha, ra, hb, rb);
        if (p < 0.0f) return false;
        if (p < face_pen) { face_pen = p; face_axis = L; face_ref = 0; }
    }
    for (int i = 0; i < 3; ++i) {
        Vec3 L = obb_axis(rb, i);
        f32 p = obb_axis_penetration(L, t, ha, ra, hb, rb);
        if (p < 0.0f) return false;
        if (p < face_pen) { face_pen = p; face_axis = L; face_ref = 1; }
    }

    // SAT: 9 edge-cross axes (track minimum-penetration edge).
    f32 edge_pen = 1e30f; Vec3 edge_axis{}; bool have_edge = false;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            Vec3 L = Vec3::cross(obb_axis(ra, i), obb_axis(rb, j));
            f32 ls = L.length_sq();
            if (ls < 1e-6f) continue;  // parallel edges → degenerate axis
            L = L / std::sqrt(ls);
            f32 p = obb_axis_penetration(L, t, ha, ra, hb, rb);
            if (p < 0.0f) return false;
            if (p < edge_pen) { edge_pen = p; edge_axis = L; have_edge = true; }
        }
    }

    // Prefer a face axis unless an edge axis is clearly the smaller overlap.
    const bool use_edge = have_edge && (edge_pen < face_pen * 0.98f - 0.001f);

    if (use_edge) {
        Vec3 n = edge_axis;
        if (Vec3::dot(n, t) < 0.0f) n = -n;  // orient A -> B
        Vec3 sup_a = pa;
        Vec3 sup_b = pb;
        for (int i = 0; i < 3; ++i) {
            Vec3 ax = obb_axis(ra, i);
            sup_a += ax * ((Vec3::dot(ax, n) >= 0.0f ? 1.0f : -1.0f) * he_at(ha, i));
            Vec3 bx = obb_axis(rb, i);
            sup_b += bx * ((Vec3::dot(bx, n) >= 0.0f ? -1.0f : 1.0f) * he_at(hb, i));
        }
        ContactPoint cp;
        cp.normal = n;
        cp.penetration = edge_pen;
        cp.position = (sup_a + sup_b) * 0.5f;
        m.add_contact(cp);
        return true;
    }

    // === Face contact: reference / incident face clipping ===
    Vec3 n = face_axis;
    if (Vec3::dot(n, t) < 0.0f) n = -n;  // orient A -> B

    const bool ref_is_a = (face_ref == 0);
    const Vec3 c_ref = ref_is_a ? pa : pb;
    const RotMat r_ref = ref_is_a ? ra : rb;
    const Vec3 h_ref = ref_is_a ? ha : hb;
    const Vec3 c_inc = ref_is_a ? pb : pa;
    const RotMat r_inc = ref_is_a ? rb : ra;
    const Vec3 h_inc = ref_is_a ? hb : ha;
    const Vec3 ref_n = ref_is_a ? n : -n;  // outward from reference toward incident

    // Reference face = reference box axis most aligned with ref_n.
    int ref_axis = 0; f32 best = -1e30f;
    for (int i = 0; i < 3; ++i) {
        f32 d = Vec3::dot(obb_axis(r_ref, i), ref_n);
        if (std::abs(d) > std::abs(best)) { best = d; ref_axis = i; }
    }
    const f32 ref_sign = (best >= 0.0f) ? 1.0f : -1.0f;
    const int ru = (ref_axis + 1) % 3, rv = (ref_axis + 2) % 3;
    const Vec3 ref_u = obb_axis(r_ref, ru); const f32 ref_e0 = he_at(h_ref, ru);
    const Vec3 ref_v = obb_axis(r_ref, rv); const f32 ref_e1 = he_at(h_ref, rv);
    const Vec3 ref_face_c = c_ref + obb_axis(r_ref, ref_axis) * (ref_sign * he_at(h_ref, ref_axis));

    // Incident face = incident box face most anti-parallel to ref_n.
    int inc_axis = 0; f32 best_abs = -1e30f; f32 inc_dot = 0.0f;
    for (int i = 0; i < 3; ++i) {
        f32 d = Vec3::dot(obb_axis(r_inc, i), ref_n);
        if (std::abs(d) > best_abs) { best_abs = std::abs(d); inc_axis = i; inc_dot = d; }
    }
    const f32 inc_sign = (inc_dot > 0.0f) ? -1.0f : 1.0f;  // face normal opposes ref_n
    const int iu = (inc_axis + 1) % 3, iv = (inc_axis + 2) % 3;
    const Vec3 inc_u = obb_axis(r_inc, iu); const f32 inc_e0 = he_at(h_inc, iu);
    const Vec3 inc_v = obb_axis(r_inc, iv); const f32 inc_e1 = he_at(h_inc, iv);
    const Vec3 inc_face_c = c_inc + obb_axis(r_inc, inc_axis) * (inc_sign * he_at(h_inc, inc_axis));

    // Incident face quad (4 world-space corners).
    Vec3 poly[32];
    int pn = 4;
    poly[0] = inc_face_c + inc_u * inc_e0 + inc_v * inc_e1;
    poly[1] = inc_face_c - inc_u * inc_e0 + inc_v * inc_e1;
    poly[2] = inc_face_c - inc_u * inc_e0 - inc_v * inc_e1;
    poly[3] = inc_face_c + inc_u * inc_e0 - inc_v * inc_e1;

    // Sutherland-Hodgman clip against the 4 side planes of the reference face.
    auto clip = [&](const Vec3& plane_pt, const Vec3& inward) {
        Vec3 out[32]; int on = 0;
        for (int i = 0; i < pn; ++i) {
            const Vec3 cur = poly[i];
            const Vec3 nxt = poly[(i + 1) % pn];
            const f32 dc = Vec3::dot(inward, cur - plane_pt);
            const f32 dn = Vec3::dot(inward, nxt - plane_pt);
            const bool ci = dc >= 0.0f, ni = dn >= 0.0f;
            if (ci) out[on++] = cur;
            if (ci != ni) out[on++] = cur + (nxt - cur) * (dc / (dc - dn));
        }
        pn = on;
        for (int i = 0; i < pn; ++i) poly[i] = out[i];
    };
    clip(ref_face_c + ref_u * ref_e0, -ref_u);
    clip(ref_face_c - ref_u * ref_e0,  ref_u);
    clip(ref_face_c + ref_v * ref_e1, -ref_v);
    clip(ref_face_c - ref_v * ref_e1,  ref_v);

    // Keep clipped points on or below the reference face → real contacts.
    int added = 0;
    for (int i = 0; i < pn; ++i) {
        const f32 sd = Vec3::dot(ref_n, poly[i] - ref_face_c);  // outward signed dist
        if (sd <= 1e-4f) {
            ContactPoint cp;
            cp.normal = n;                          // A -> B
            cp.penetration = (sd < 0.0f) ? -sd : 0.0f;
            cp.position = poly[i];                  // point on incident surface
            m.add_contact(cp);
            ++added;
        }
    }
    if (added == 0) {  // defensive: overlap proven by SAT, emit one point
        ContactPoint cp;
        cp.normal = n;
        cp.penetration = face_pen;
        cp.position = inc_face_c;
        m.add_contact(cp);
    }
    return true;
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
    ContactManifold m;
    m.body_a = 0; m.body_b = 0;

    ShapeType ta = a.type, tb = b.type;

    // Helper: get sphere info
    auto get_sphere = [](ShapeType t, const void* data) -> f32 {
        if (t == ShapeType::kSphere && data) return static_cast<const Sphere*>(data)->radius();
        return -1.0f;
    };
    auto is_capsule = [](ShapeType t, const void* data) -> bool {
        return t == ShapeType::kCapsule && data;
    };
    auto is_hull = [](ShapeType t, const void* data) -> bool {
        return t == ShapeType::kHull && data;
    };
    // Helper: get box half extents
    auto get_box = [](ShapeType t, const void* data) -> bool {
        return t == ShapeType::kBox && data;
    };
    auto get_box_he = [](const void* data) -> Vec3 {
        return static_cast<const Box*>(data)->half_extents();
    };

    auto add_sphere_sphere = [&](const Vec3& pa, f32 r1, const Vec3& pb, f32 r2) -> bool {
        Vec3 d = {pb.x-pa.x, pb.y-pa.y, pb.z-pa.z}; // pb-pa: from A toward B
        f32 dsq = d.x*d.x+d.y*d.y+d.z*d.z;
        f32 sr=r1+r2;
        if(dsq <= sr*sr && dsq > 0.000001f){
            f32 dist=std::sqrt(dsq);
            ContactPoint cp;
            cp.normal={d.x/dist, d.y/dist, d.z/dist};
            cp.penetration=sr-dist;
            cp.position={pa.x-cp.normal.x*r1, pa.y-cp.normal.y*r1, pa.z-cp.normal.z*r1};
            m.add_contact(cp);
            return true;
        }
        return false;
    };

    auto sphere_vs_box = [&](const CollisionShapeData& s, const CollisionShapeData& bx) -> bool {
        f32 r = s.type==ShapeType::kSphere&&s.shape_specific_data?static_cast<const Sphere*>(s.shape_specific_data)->radius():0.5f;
        Vec3 he = static_cast<const Box*>(bx.shape_specific_data)->half_extents();
        // Transform sphere center to box local space
        Vec3 world_d = {s.position.x-bx.position.x, s.position.y-bx.position.y, s.position.z-bx.position.z};
        Vec3 local_center;
        // Handle box rotation
        f32 qx=bx.rotation.x, qy=bx.rotation.y, qz=bx.rotation.z, qw=bx.rotation.w;
        if(qx!=0||qy!=0||qz!=0){
            RotMat rm = quat_to_rot_mat(qx,qy,qz,qw);
            local_center = rotate_world_to_local(rm, world_d);
        }else{
            local_center = world_d;
        }
        // Clamp to box extents
        float cx=local_center.x; if(cx<-he.x)cx=-he.x; else if(cx>he.x)cx=he.x;
        float cy=local_center.y; if(cy<-he.y)cy=-he.y; else if(cy>he.y)cy=he.y;
        float cz=local_center.z; if(cz<-he.z)cz=-he.z; else if(cz>he.z)cz=he.z;
        Vec3 local_closest{cx, cy, cz};
        // Check distance in local space
        Vec3 local_delta = {local_center.x-local_closest.x, local_center.y-local_closest.y, local_center.z-local_closest.z};
        float dsq=local_delta.x*local_delta.x+local_delta.y*local_delta.y+local_delta.z*local_delta.z;
        // Handle deep penetration (sphere center at/near box center → dsq≈0)
        Vec3 local_normal;
        if (dsq < 0.000001f) {
            // Use nearest face normal as push direction
            float dists[6] = {he.x-local_center.x, local_center.x+he.x, he.y-local_center.y, local_center.y+he.y, he.z-local_center.z, local_center.z+he.z};
            Vec3 faces[6] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
            int best_i = 0; float best_d = 1e30f;
            for (int fi=0;fi<6;fi++){if(dists[fi]>=0&&dists[fi]<best_d){best_d=dists[fi];best_i=fi;}}
            local_normal = faces[best_i]; // push toward nearest face outward
            dsq = 1.0f; // non-zero to pass check below
        } else {
            local_normal = {local_delta.x/std::sqrt(dsq), local_delta.y/std::sqrt(dsq), local_delta.z/std::sqrt(dsq)};
        }
        if(dsq <= r*r){
            float dist=std::sqrt(dsq);
            // Transform normal back to world space
            Vec3 world_normal;
            if(qx!=0||qy!=0||qz!=0){
                RotMat rm = quat_to_rot_mat(qx,qy,qz,qw);
                world_normal = rotate_local_to_world(rm, local_normal, {0,0,0});
            }else{
                world_normal = local_normal;
            }
            // Compute world-space closest point
            Vec3 world_closest;
            if(qx!=0||qy!=0||qz!=0){
                RotMat rm = quat_to_rot_mat(qx,qy,qz,qw);
                world_closest = rotate_local_to_world(rm, local_closest, bx.position);
            }else{
                world_closest = {bx.position.x+cx, bx.position.y+cy, bx.position.z+cz};
            }
            ContactPoint cp;
            cp.normal = world_normal;
            cp.penetration = r-dist;
            cp.position = world_closest;
            m.add_contact(cp);
            return true;
        }
        return false;
    };

    auto box_vs_box = [&](const CollisionShapeData& a, const CollisionShapeData& b) -> bool {
        Vec3 ha = static_cast<const Box*>(a.shape_specific_data)->half_extents();
        Vec3 hb = static_cast<const Box*>(b.shape_specific_data)->half_extents();
        RotMat ra = quat_to_rot_mat(a.rotation.x, a.rotation.y, a.rotation.z, a.rotation.w);
        RotMat rb = quat_to_rot_mat(b.rotation.x, b.rotation.y, b.rotation.z, b.rotation.w);
        // Rotation-aware OBB SAT + face clipping → multi-point manifold, normal A->B.
        return obb_obb_contacts(a.position, ra, ha, b.position, rb, hb, m);
    };

    auto capsule_vs_sphere = [&](const CollisionShapeData& cap, const CollisionShapeData& sph) -> bool {
        auto* c = static_cast<const Capsule*>(cap.shape_specific_data);
        float cr = c->radius(), chh = c->half_height();
        float sr = static_cast<const Sphere*>(sph.shape_specific_data)->radius();
        // Sphere center → capsule local space
        Vec3 wd = {sph.position.x - cap.position.x, sph.position.y - cap.position.y, sph.position.z - cap.position.z};
        Vec3 lc;
        f32 qx=cap.rotation.x, qy=cap.rotation.y, qz=cap.rotation.z, qw=cap.rotation.w;
        if(qx!=0||qy!=0||qz!=0){
            RotMat rm = quat_to_rot_mat(qx,qy,qz,qw);
            lc = rotate_world_to_local(rm, wd);
        }else{lc=wd;}
        // Closest point on capsule axis segment to sphere center
        float t = lc.y;
        if(t<-chh)t=-chh; else if(t>chh)t=chh;
        Vec3 local_pt{0,t,0};
        Vec3 local_axis{lc.x - local_pt.x, lc.y - local_pt.y, lc.z - local_pt.z};
        float dsq = local_axis.x*local_axis.x + local_axis.y*local_axis.y + local_axis.z*local_axis.z;
        float sum_r = cr + sr;
        if(dsq < sum_r*sum_r && dsq > 0.000001f){
            float dist = std::sqrt(dsq);
            Vec3 local_norm = {local_axis.x/dist, local_axis.y/dist, local_axis.z/dist};
            Vec3 world_norm;
            if(qx!=0||qy!=0||qz!=0){
                RotMat rm = quat_to_rot_mat(qx,qy,qz,qw);
                world_norm = rotate_local_to_world(rm, local_norm, {0,0,0});
            }else{world_norm=local_norm;}
            Vec3 world_pt;
            if(qx!=0||qy!=0||qz!=0){
                RotMat rm = quat_to_rot_mat(qx,qy,qz,qw);
                world_pt = rotate_local_to_world(rm, local_pt, cap.position);
            }else{world_pt={cap.position.x+local_pt.x, cap.position.y+local_pt.y, cap.position.z+local_pt.z};}
            ContactPoint cp;
            cp.normal = world_norm;
            cp.penetration = sum_r - dist;
            cp.position = {world_pt.x + world_norm.x * cr, world_pt.y + world_norm.y * cr, world_pt.z + world_norm.z * cr};
            m.add_contact(cp);
            return true;
        }
        return false;
    };

    // Dispatch
    f32 ca_r = get_sphere(ta, a.shape_specific_data);
    f32 cb_r = get_sphere(tb, b.shape_specific_data);
    bool ba = get_box(ta, a.shape_specific_data);
    bool bb_ = get_box(tb, b.shape_specific_data);
    bool ca = is_capsule(ta, a.shape_specific_data);
    bool cb = is_capsule(tb, b.shape_specific_data);
    bool ha = is_hull(ta, a.shape_specific_data);
    bool hb = is_hull(tb, b.shape_specific_data);

    if(ca_r>=0 && cb_r>=0){
        add_sphere_sphere(a.position, ca_r, b.position, cb_r);
    }else if(ca_r>=0 && cb){
        capsule_vs_sphere(b, a);  // b is capsule, a is sphere
    }else if(ca && cb_r>=0){
        capsule_vs_sphere(a, b);  // a is capsule, b is sphere
    }else if(ca_r>=0 && bb_){
        sphere_vs_box(a, b);
    }else if(ba && cb_r>=0){
        sphere_vs_box(b, a);
    }else if(ba && bb_){
        // Box-Box: use SAT always (AABB approximation works for moderate rotation)
        box_vs_box(a, b);
    }else if(ha || hb){
        // Hull collision: vertex-vs-face penetration detection
        auto hull_vs_shape = [&](const CollisionShapeData& hull, const CollisionShapeData& other) -> bool {
            auto* h = static_cast<const Hull*>(hull.shape_specific_data);
            if (!h || h->points().empty()) return false;
            const auto& verts = h->points();
            f32 qx=hull.rotation.x, qy=hull.rotation.y, qz=hull.rotation.z, qw=hull.rotation.w;

            if (other.type == ShapeType::kBox && other.shape_specific_data) {
                // Transform hull vertices to box local space
                auto* bx = static_cast<const Box*>(other.shape_specific_data);
                Vec3 he = bx->half_extents();
                f32 bqx=other.rotation.x, bqy=other.rotation.y, bqz=other.rotation.z, bqw=other.rotation.w;
                RotMat rm_h = quat_to_rot_mat(qx, qy, qz, qw);
                RotMat rm_b = quat_to_rot_mat(bqx, bqy, bqz, bqw);
                // Inverse box rotation to go to box-local
                RotMat rm_b_inv = {rm_b.m00, rm_b.m10, rm_b.m20,
                                    rm_b.m01, rm_b.m11, rm_b.m21,
                                    rm_b.m02, rm_b.m12, rm_b.m22};
                // Find penetrating vertex: must be inside box on ALL axes
                f32 best_pen = 0.0f; Vec3 best_pt, best_n;
                Vec3 fn2[6] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
                for (auto& v : verts) {
                    Vec3 wv = rotate_local_to_world(rm_h, v, hull.position);
                    Vec3 lv = rotate_world_to_local(rm_b_inv, {wv.x-other.position.x, wv.y-other.position.y, wv.z-other.position.z});
                    // Check if vertex is inside the box
                    if (lv.x < -he.x || lv.x > he.x) continue;
                    if (lv.y < -he.y || lv.y > he.y) continue;
                    if (lv.z < -he.z || lv.z > he.z) continue;
                    // Vertex is inside → compute shallowest penetration (closest face)
                    f32 gaps[6] = {he.x-lv.x, lv.x+he.x, he.y-lv.y, lv.y+he.y, he.z-lv.z, lv.z+he.z};
                    // Find the face with smallest positive gap
                    f32 min_gap = 1e30f; int best_fi = -1;
                    for (int fi=0; fi<6; fi++) {
                        if (gaps[fi] > 0 && gaps[fi] < min_gap) {
                            min_gap = gaps[fi]; best_fi = fi;
                        }
                    }
                    if (best_fi >= 0 && min_gap > best_pen) {
                        best_pen = min_gap;
                        best_pt = wv;
                        best_n = rotate_local_to_world(rm_b, fn2[best_fi], {0,0,0});
                    }
                }
                if (best_pen > 0.0f) {
                    ContactPoint cp;
                    cp.normal = best_n;
                    cp.penetration = best_pen;
                    cp.position = best_pt;
                    m.add_contact(cp);
                    return true;
                }
                return false;
            }
            // Other shapes: vertex vs AABB penetration
            auto* os = static_cast<const ICollisionShape*>(other.shape_specific_data);
            if (!os) return false;
            auto oaabb = os->aabb();
            Vec3 omin = {oaabb.min.x+other.position.x, oaabb.min.y+other.position.y, oaabb.min.z+other.position.z};
            Vec3 omax = {oaabb.max.x+other.position.x, oaabb.max.y+other.position.y, oaabb.max.z+other.position.z};
            RotMat rm = quat_to_rot_mat(qx, qy, qz, qw);
            f32 best_pen3 = 0.0f; Vec3 best_pt3, best_n3;
            for (auto& v : verts) {
                Vec3 wv = rotate_local_to_world(rm, v, hull.position);
                f32 pen3[6] = {omin.x-wv.x, wv.x-omax.x, omin.y-wv.y, wv.y-omax.y, omin.z-wv.z, wv.z-omax.z};
                Vec3 dirs2[6] = {{-1,0,0},{1,0,0},{0,-1,0},{0,1,0},{0,0,-1},{0,0,1}};
                for (int fi=0; fi<6; fi++) {
                    if (pen3[fi] > best_pen3) { best_pen3=pen3[fi]; best_pt3=wv; best_n3=dirs2[fi]; }
                }
            }
            if (best_pen3 > 0.0f) {
                ContactPoint cp;
                cp.normal = best_n3;
                cp.penetration = best_pen3;
                cp.position = best_pt3;
                m.add_contact(cp);
                return true;
            }
            return false;
        };

        if (ha) hull_vs_shape(a, b);
        if (hb) hull_vs_shape(b, a);
    }else{
        // Generic fallback: GJK+EPA for any shape combination
        auto supp_a = make_support(ta, a.shape_specific_data, a.position, a.rotation);
        auto supp_b = make_support(tb, b.shape_specific_data, b.position, b.rotation);
        GjkDetector::ShapeData sda{supp_a}, sdb{supp_b};
        auto gjk_result = gjk_.intersect(sda, a.position, a.rotation, sdb, b.position, b.rotation);
        if (gjk_result.intersecting) {
            m.body_a = 0; m.body_b = 0;
            if (gjk_result.simplex.size() >= 4) {
                auto epa_result = epa_.compute_penetration(gjk_result.simplex, sda, sdb);
                for (auto& cp : epa_result.points) m.add_contact(cp);
            } else {
                Vec3 delta = {gjk_result.closest_b.x - gjk_result.closest_a.x,
                              gjk_result.closest_b.y - gjk_result.closest_a.y,
                              gjk_result.closest_b.z - gjk_result.closest_a.z};
                f32 dist = std::sqrt(delta.x*delta.x + delta.y*delta.y + delta.z*delta.z);
                if (dist > 0.0001f) {
                    ContactPoint cp;
                    cp.normal = {delta.x/dist, delta.y/dist, delta.z/dist};
                    cp.penetration = dist;
                    cp.position = {gjk_result.closest_a.x, gjk_result.closest_a.y, gjk_result.closest_a.z};
                    m.add_contact(cp);
                }
            }
        }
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
    case ShapeType::kCylinder: {
        const auto* c = static_cast<const Cylinder*>(data);
        if (!c) return [pos](const Vec3&) { return pos; };
        f32 r = c->radius(), hh = c->half_height();
        f32 qx=rot.x,qy=rot.y,qz=rot.z,qw=rot.w;
        RotMat rm = quat_to_rot_mat(qx, qy, qz, qw);
        return [pos, r, hh, rm](const Vec3& world_dir) -> Vec3 {
            Vec3 ld = rotate_world_to_local(rm, world_dir);
            // Radial component in XZ plane
            f32 rx = ld.x, rz = ld.z;
            f32 rlen = std::sqrt(rx*rx + rz*rz);
            Vec3 sp(0, (ld.y > 0) ? hh : -hh, 0);
            if (rlen > 1e-10f) { sp.x += rx / rlen * r; sp.z += rz / rlen * r; }
            return rotate_local_to_world(rm, sp, pos);
        };
    }
    case ShapeType::kCone: {
        const auto* c = static_cast<const Cone*>(data);
        if (!c) return [pos](const Vec3&) { return pos; };
        f32 r = c->radius(), hh = c->half_height();
        f32 qx=rot.x,qy=rot.y,qz=rot.z,qw=rot.w;
        RotMat rm = quat_to_rot_mat(qx, qy, qz, qw);
        return [pos, r, hh, rm](const Vec3& world_dir) -> Vec3 {
            Vec3 ld = rotate_world_to_local(rm, world_dir);
            f32 rx = ld.x, rz = ld.z;
            f32 rlen = std::sqrt(rx*rx + rz*rz);
            // Cone tip at +hh, base radius at -hh
            f32 t = (ld.y > 0) ? hh : -hh;
            f32 rr = (ld.y > 0) ? 0.0f : r; // tip has radius 0, base has radius r
            Vec3 sp(0, t, 0);
            if (rlen > 1e-10f && rr > 0) { sp.x += rx / rlen * rr; sp.z += rz / rlen * rr; }
            return rotate_local_to_world(rm, sp, pos);
        };
    }
    case ShapeType::kMesh: {
        const auto* m = static_cast<const Mesh*>(data);
        if (!m || m->vertices().empty()) return [pos](const Vec3&) { return pos; };
        std::vector<Vec3> verts = m->vertices();
        f32 qx=rot.x,qy=rot.y,qz=rot.z,qw=rot.w;
        RotMat rm = quat_to_rot_mat(qx, qy, qz, qw);
        return [pos, verts, rm](const Vec3& world_dir) -> Vec3 {
            Vec3 ld = rotate_world_to_local(rm, world_dir);
            f32 best_d = -1e30f; Vec3 best = verts[0];
            for(auto& v:verts){ f32 d=v.x*ld.x+v.y*ld.y+v.z*ld.z; if(d>best_d){best_d=d;best=v;} }
            return rotate_local_to_world(rm, best, pos);
        };
    }
    case ShapeType::kHeightfield: {
        // Heightfield: approximate as AABB box
        const auto* hf = static_cast<const ICollisionShape*>(data);
        if (!hf) return [pos](const Vec3&) { return pos; };
        auto aabb = hf->aabb();
        Vec3 he = {(aabb.max.x-aabb.min.x)*0.5f, (aabb.max.y-aabb.min.y)*0.5f, (aabb.max.z-aabb.min.z)*0.5f};
        f32 qx=rot.x,qy=rot.y,qz=rot.z,qw=rot.w;
        RotMat rm = quat_to_rot_mat(qx, qy, qz, qw);
        return [pos, he, rm](const Vec3& world_dir) -> Vec3 {
            Vec3 local_dir = rotate_world_to_local(rm, world_dir);
            return rotate_local_to_world(rm, Vec3(local_dir.x>=0?he.x:-he.x, local_dir.y>=0?he.y:-he.y, local_dir.z>=0?he.z:-he.z), pos);
        };
    }
    default:
        // Any unknown shape: use its AABB as a box approximation
        if (data) {
            auto* shape = static_cast<const ICollisionShape*>(data);
            auto aabb2 = shape->aabb();
            Vec3 he2 = {(aabb2.max.x-aabb2.min.x)*0.5f, (aabb2.max.y-aabb2.min.y)*0.5f, (aabb2.max.z-aabb2.min.z)*0.5f};
            if (he2.x > 0 || he2.y > 0 || he2.z > 0) {
                return [pos, he2](const Vec3& world_dir) -> Vec3 {
                    return Vec3(pos.x+(world_dir.x>=0?he2.x:-he2.x), pos.y+(world_dir.y>=0?he2.y:-he2.y), pos.z+(world_dir.z>=0?he2.z:-he2.z));
                };
            }
        }
        return [pos](const Vec3&) { return pos; };
    }
}

} // namespace okn::physics
