#include <okn/physics/detection/gjk.hpp>
#include <cmath>
#include <algorithm>
#include <array>

namespace okn::physics {

using okn::math::Vec3;
using okn::math::f32;
using okn::math::u32;
using okn::math::Quat;

namespace {

constexpr f32 kGjkEpsilon = 1e-6f;
constexpr u32 kMaxIterations = 64;

[[nodiscard]] auto same_direction(const Vec3& a, const Vec3& b) -> bool {
    return Vec3::dot(a, b) > 0.0f;
}

auto closest_on_segment(const Vec3& a, const Vec3& b) -> std::pair<Vec3, bool> {
    Vec3 ab = b - a;
    f32 t = -Vec3::dot(a, ab) / Vec3::dot(ab, ab);
    if (t <= 0.0f) {
        return {a, false};
    }
    if (t >= 1.0f) {
        return {b, false};
    }
    return {a + ab * t, true};
}

auto closest_on_triangle(const Vec3& a, const Vec3& b, const Vec3& c) -> std::tuple<Vec3, bool, bool, bool> {
    Vec3 ab = b - a;
    Vec3 ac = c - a;
    Vec3 n = Vec3::cross(ab, ac);
    f32 n_len_sq = n.length_sq();

    if (n_len_sq < kGjkEpsilon * kGjkEpsilon) {
        auto [cp, _] = closest_on_segment(a, b);
        return {cp, true, false, false};
    }

    Vec3 ap = -a;
    f32 vc = Vec3::dot(Vec3::cross(ab, ap), n);
    f32 va = Vec3::dot(Vec3::cross(ap, ac), n);
    f32 vb = Vec3::dot(Vec3::cross(ap, c - b), n);
    (void)vb;

    if (vc <= 0.0f && va >= 0.0f) {
        auto [cp, _] = closest_on_segment(a, b);
        return {cp, false, true, false};
    }

    f32 va2 = Vec3::dot(Vec3::cross(b - c, -c), n);
    f32 vb2 = Vec3::dot(Vec3::cross(-c, a - c), n);
    (void)va2;
    (void)vb2;

    Vec3 bp = -b;
    f32 d3 = Vec3::dot(ab, bp);
    f32 d4 = Vec3::dot(ac, bp);
    if (d3 >= 0.0f && d4 <= d3) {
        return {b, false, false, false};
    }

    Vec3 cp_point = -c;
    f32 d5 = Vec3::dot(ab, cp_point);
    f32 d6 = Vec3::dot(ac, cp_point);
    if (d6 >= 0.0f && d5 <= d6) {
        return {c, false, false, false};
    }

    f32 denom = 1.0f / n_len_sq;
    Vec3 closest = n * (Vec3::dot(n, ap) * denom);
    return {closest, false, false, false};
}

auto barycentric_coords(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& p) -> std::tuple<f32, f32, f32> {
    Vec3 v0 = b - a;
    Vec3 v1 = c - a;
    Vec3 v2 = p - a;
    f32 d00 = Vec3::dot(v0, v0);
    f32 d01 = Vec3::dot(v0, v1);
    f32 d11 = Vec3::dot(v1, v1);
    f32 d20 = Vec3::dot(v2, v0);
    f32 d21 = Vec3::dot(v2, v1);
    f32 denom = d00 * d11 - d01 * d01;
    if (std::abs(denom) < 1e-12f) {
        return {1.0f / 3.0f, 1.0f / 3.0f, 1.0f / 3.0f};
    }
    f32 v = (d11 * d20 - d01 * d21) / denom;
    f32 w = (d00 * d21 - d01 * d20) / denom;
    f32 u = 1.0f - v - w;
    return {u, v, w};
}

} // namespace

auto GjkDetector::make_world_support(const ShapeData& shape, const Vec3& pos, const Quat& rot)
    -> std::function<Vec3(const Vec3&)> {
    if (!shape.support) {
        return [pos](const Vec3&) { return pos; };
    }

    f32 qx = rot.x;
    f32 qy = rot.y;
    f32 qz = rot.z;
    f32 qw = rot.w;

    f32 xx = qx * qx;
    f32 yy = qy * qy;
    f32 zz = qz * qz;
    f32 xy = qx * qy;
    f32 xz = qx * qz;
    f32 yz = qy * qz;
    f32 wx = qw * qx;
    f32 wy = qw * qy;
    f32 wz = qw * qz;

    f32 m00 = 1.0f - 2.0f * (yy + zz);
    f32 m01 = 2.0f * (xy - wz);
    f32 m02 = 2.0f * (xz + wy);
    f32 m10 = 2.0f * (xy + wz);
    f32 m11 = 1.0f - 2.0f * (xx + zz);
    f32 m12 = 2.0f * (yz - wx);
    f32 m20 = 2.0f * (xz - wy);
    f32 m21 = 2.0f * (yz + wx);
    f32 m22 = 1.0f - 2.0f * (xx + yy);

    return [shape, pos, m00, m01, m02, m10, m11, m12, m20, m21, m22](const Vec3& world_dir) -> Vec3 {
        Vec3 local_dir(
            m00 * world_dir.x + m10 * world_dir.y + m20 * world_dir.z,
            m01 * world_dir.x + m11 * world_dir.y + m21 * world_dir.z,
            m02 * world_dir.x + m12 * world_dir.y + m22 * world_dir.z
        );

        Vec3 local_support = shape.support(local_dir);

        return Vec3(
            m00 * local_support.x + m01 * local_support.y + m02 * local_support.z + pos.x,
            m10 * local_support.x + m11 * local_support.y + m12 * local_support.z + pos.y,
            m20 * local_support.x + m21 * local_support.y + m22 * local_support.z + pos.z
        );
    };
}

auto GjkDetector::support_minkowski(const std::function<Vec3(const Vec3&)>& supp_a,
                                     const std::function<Vec3(const Vec3&)>& supp_b,
                                     const Vec3& dir) -> SimplexVertex {
    Vec3 pa = supp_a(dir);
    Vec3 pb = supp_b(-dir);
    return {{pa.x - pb.x, pa.y - pb.y, pa.z - pb.z}, pa, pb};
}

auto GjkDetector::update_simplex(Simplex& simplex, Vec3& search_dir) -> bool {
    switch (simplex.count) {
    case 2: {
        Vec3 a = simplex.vertices[1].point;
        Vec3 b = simplex.vertices[0].point;
        auto [closest, on_segment] = closest_on_segment(a, b);
        if (on_segment) {
            search_dir = -closest;
        } else if (closest == a) {
            simplex.vertices[0] = simplex.vertices[1];
            simplex.count = 1;
            search_dir = -a;
        } else {
            simplex.count = 1;
            search_dir = -b;
        }
        return true;
    }
    case 3: {
        Vec3 a = simplex.vertices[2].point;
        Vec3 b = simplex.vertices[1].point;
        Vec3 c = simplex.vertices[0].point;

        Vec3 ab = b - a;
        Vec3 ac = c - a;
        Vec3 abc = Vec3::cross(ab, ac);

        Vec3 ao = -a;
        Vec3 bo = -b;
        Vec3 co = -c;

        if (same_direction(Vec3::cross(abc, ac), ao)) {
            if (same_direction(ac, ao)) {
                simplex.vertices[0] = simplex.vertices[2];
                simplex.count = 1;
                search_dir = Vec3::cross(Vec3::cross(ac, ao), ac);
            } else {
                auto [cp, on_seg] = closest_on_segment(a, c);
                if (on_seg) {
                    simplex.vertices[1] = simplex.vertices[2];
                    simplex.count = 2;
                    search_dir = Vec3::cross(Vec3::cross(c - a, -a), c - a);
                } else if (cp == a) {
                    simplex.vertices[0] = simplex.vertices[2];
                    simplex.count = 1;
                    search_dir = -a;
                } else {
                    simplex.count = 1;
                    search_dir = -c;
                }
            }
        } else if (same_direction(Vec3::cross(ab, abc), ao)) {
            auto [cp, on_seg] = closest_on_segment(a, b);
            if (on_seg) {
                simplex.vertices[1] = simplex.vertices[2];
                simplex.count = 2;
                search_dir = Vec3::cross(Vec3::cross(b - a, -a), b - a);
            } else if (cp == a) {
                simplex.vertices[0] = simplex.vertices[2];
                simplex.count = 1;
                search_dir = -a;
            } else {
                simplex.vertices[0] = simplex.vertices[2];
                simplex.count = 1;
                search_dir = -b;
            }
        } else {
            f32 d = Vec3::dot(abc, ao);
            if (d > 0.0f) {
                search_dir = abc;
            } else {
                std::swap(simplex.vertices[0], simplex.vertices[1]);
                search_dir = -abc;
            }
        }
        return true;
    }
    case 4: {
        Vec3 a = simplex.vertices[3].point;
        Vec3 b = simplex.vertices[2].point;
        Vec3 c = simplex.vertices[1].point;
        Vec3 d = simplex.vertices[0].point;

        Vec3 ao = -a;

        Vec3 ab = b - a;
        Vec3 ac = c - a;
        Vec3 ad = d - a;

        f32 sabc = Vec3::dot(Vec3::cross(ab, ac), ad);
        (void)sabc;

        auto try_face_abc = [&]() -> bool {
            Vec3 n = Vec3::cross(ab, ac);
            f32 nd = Vec3::dot(n, ad);
            Vec3 face_normal = (nd > 0.0f) ? n : -n;
            if (Vec3::dot(face_normal, ao) > 0.0f) {
                simplex.vertices[2] = simplex.vertices[3];
                simplex.count = 3;
                search_dir = face_normal;
                return true;
            }
            return false;
        };

        auto try_face_acd = [&]() -> bool {
            Vec3 n = Vec3::cross(ac, ad);
            if (Vec3::dot(n, ao) < 0.0f) {
                n = -n;
            }
            f32 dot_ab = Vec3::dot(n, ab);
            if (dot_ab * Vec3::dot(n, ao) < 0.0f) {
                simplex.vertices[1] = simplex.vertices[3];
                simplex.count = 3;
                search_dir = n;
                return true;
            }
            return false;
        };

        auto try_face_adb = [&]() -> bool {
            Vec3 n = Vec3::cross(ad, ab);
            if (Vec3::dot(n, ao) < 0.0f) {
                n = -n;
            }
            f32 dot_ac = Vec3::dot(n, ac);
            if (dot_ac * Vec3::dot(n, ao) < 0.0f) {
                simplex.vertices[0] = simplex.vertices[2];
                simplex.vertices[2] = simplex.vertices[3];
                simplex.count = 3;
                search_dir = n;
                return true;
            }
            return false;
        };

        if (try_face_abc() || try_face_acd() || try_face_adb()) {
            return true;
        }

        return false;
    }
    default:
        return false;
    }
}

auto GjkDetector::compute_closest_points(const Simplex& simplex) -> std::pair<Vec3, Vec3> {
    if (simplex.count == 0) {
        return {Vec3::zero(), Vec3::zero()};
    }

    if (simplex.count == 1) {
        return {simplex.vertices[0].support_a, simplex.vertices[0].support_b};
    }

    if (simplex.count == 2) {
        Vec3 a = simplex.vertices[1].point;
        Vec3 b = simplex.vertices[0].point;
        auto [closest, _] = closest_on_segment(a, b);

        f32 len_ab = (b - a).length_sq();
        if (len_ab < kGjkEpsilon * kGjkEpsilon) {
            return {simplex.vertices[0].support_a, simplex.vertices[0].support_b};
        }

        f32 t = (closest - a).length() / std::sqrt(len_ab);
        t = std::clamp(t, 0.0f, 1.0f);

        Vec3 cp_a = simplex.vertices[1].support_a + (simplex.vertices[0].support_a - simplex.vertices[1].support_a) * t;
        Vec3 cp_b = simplex.vertices[1].support_b + (simplex.vertices[0].support_b - simplex.vertices[1].support_b) * t;
        return {cp_a, cp_b};
    }

    if (simplex.count == 3) {
        Vec3 a = simplex.vertices[2].point;
        Vec3 b = simplex.vertices[1].point;
        Vec3 c = simplex.vertices[0].point;

        auto [u, v, w] = barycentric_coords(a, b, c, Vec3::zero());

        u = std::clamp(u, 0.0f, 1.0f);
        v = std::clamp(v, 0.0f, 1.0f);
        w = std::clamp(w, 0.0f, 1.0f);
        f32 sum = u + v + w;
        if (sum < kGjkEpsilon) {
            return {simplex.vertices[2].support_a, simplex.vertices[2].support_b};
        }
        u /= sum;
        v /= sum;
        w /= sum;

        Vec3 cp_a = simplex.vertices[2].support_a * u + simplex.vertices[1].support_a * v + simplex.vertices[0].support_a * w;
        Vec3 cp_b = simplex.vertices[2].support_b * u + simplex.vertices[1].support_b * v + simplex.vertices[0].support_b * w;
        return {cp_a, cp_b};
    }

    {
        auto [u, v, w] = barycentric_coords(
            simplex.vertices[3].point, simplex.vertices[2].point, simplex.vertices[1].point, simplex.vertices[0].point);
        f32 t = u;
        (void)t;

        f32 d0 = simplex.vertices[0].point.length_sq();
        f32 d1 = simplex.vertices[1].point.length_sq();
        f32 d2 = simplex.vertices[2].point.length_sq();
        f32 d3 = simplex.vertices[3].point.length_sq();

        std::array<f32, 4> dists = {d0, d1, d2, d3};
        f32 min_dist = dists[0];
        u32 min_idx = 0;
        for (u32 i = 1; i < 4; ++i) {
            if (dists[i] < min_dist) {
                min_dist = dists[i];
                min_idx = i;
            }
        }
        return {simplex.vertices[min_idx].support_a, simplex.vertices[min_idx].support_b};
    }
}

auto GjkDetector::intersect(const ShapeData& shape_a, const Vec3& pos_a, const Quat& rot_a,
                             const ShapeData& shape_b, const Vec3& pos_b, const Quat& rot_b) -> Result {
    Result result{};
    result.intersecting = false;
    result.distance = 0.0f;

    auto supp_a = make_world_support(shape_a, pos_a, rot_a);
    auto supp_b = make_world_support(shape_b, pos_b, rot_b);

    Vec3 init_dir = pos_b - pos_a;
    if (init_dir.length_sq() < kGjkEpsilon * kGjkEpsilon) {
        init_dir = Vec3{1.0f, 0.0f, 0.0f};
    }

    Simplex simplex{};
    {
        auto sv = support_minkowski(supp_a, supp_b, init_dir);
        simplex.vertices[0] = sv;
        simplex.count = 1;
        result.simplex.push_back(simplex.vertices[0].point);
    }

    Vec3 search_dir = -simplex.vertices[0].point;

    for (u32 iter = 0; iter < kMaxIterations; ++iter) {
        auto sv = support_minkowski(supp_a, supp_b, search_dir);
        result.simplex.push_back(sv.point);

        if (Vec3::dot(sv.point, search_dir) < 0.0f) {
            auto [ca, cb] = compute_closest_points(simplex);
            result.closest_a = ca;
            result.closest_b = cb;
            result.distance = Vec3::distance(ca, cb);
            result.intersecting = false;
            return result;
        }

        simplex.vertices[simplex.count] = sv;
        ++simplex.count;

        bool progressed = update_simplex(simplex, search_dir);

        if (!progressed) {
            result.intersecting = true;

            Vec3 origin(0.0f, 0.0f, 0.0f);
            auto [u, v, w] = barycentric_coords(
                simplex.vertices[3].point, simplex.vertices[2].point, simplex.vertices[1].point, simplex.vertices[0].point);
            f32 t = u;
            (void)t;

            result.simplex.clear();
            for (u32 i = 0; i < simplex.count; ++i) {
                result.simplex.push_back(simplex.vertices[i].point);
            }

            Vec3 cp_a = Vec3::zero();
            Vec3 cp_b = Vec3::zero();
            {
                f32 d0 = simplex.vertices[0].point.length_sq();
                f32 d1 = simplex.vertices[1].point.length_sq();
                f32 d2 = simplex.vertices[2].point.length_sq();
                f32 d3 = simplex.vertices[3].point.length_sq();
                f32 inv_sum = 1.0f / (d0 + d1 + d2 + d3 + kGjkEpsilon);
                f32 w0 = d0 * inv_sum;
                f32 w1 = d1 * inv_sum;
                f32 w2 = d2 * inv_sum;
                f32 w3 = d3 * inv_sum;
                cp_a = simplex.vertices[0].support_a * w0 + simplex.vertices[1].support_a * w1
                     + simplex.vertices[2].support_a * w2 + simplex.vertices[3].support_a * w3;
                cp_b = simplex.vertices[0].support_b * w0 + simplex.vertices[1].support_b * w1
                     + simplex.vertices[2].support_b * w2 + simplex.vertices[3].support_b * w3;
            }

            result.closest_a = cp_a;
            result.closest_b = cp_b;
            result.distance = 0.0f;
            (void)origin;
            return result;
        }

        if (simplex.count == 1) {
            search_dir = -simplex.vertices[0].point;
        }

        if (search_dir.length_sq() < kGjkEpsilon * kGjkEpsilon) {
            result.intersecting = true;
            auto [ca, cb] = compute_closest_points(simplex);
            result.closest_a = ca;
            result.closest_b = cb;
            result.distance = 0.0f;
            result.simplex.clear();
            for (u32 i = 0; i < simplex.count; ++i) {
                result.simplex.push_back(simplex.vertices[i].point);
            }
            return result;
        }
    }

    result.intersecting = false;
    auto [ca, cb] = compute_closest_points(simplex);
    result.closest_a = ca;
    result.closest_b = cb;
    result.distance = Vec3::distance(ca, cb);
    return result;
}

} // namespace okn::physics
