#include <okn/physics/shapes/heightfield.hpp>
#include <algorithm>
#include <cmath>
#include <limits>

namespace okn::physics {

Heightfield::Heightfield()
    : rows_(0), cols_(0), heights_(), scale_(1.0f, 1.0f, 1.0f) {}

Heightfield::Heightfield(u32 rows, u32 cols, std::vector<f32> heights, const Vec3& scale)
    : rows_(rows), cols_(cols), heights_(std::move(heights)), scale_(scale) {}

auto Heightfield::type_id() const -> u32 {
    return static_cast<u32>(ShapeType::kHeightfield);
}

auto Heightfield::volume() const -> f32 {
    if (rows_ < 2 || cols_ < 2 || heights_.size() < rows_ * cols_) {
        return 0.0f;
    }

    f32 cell_area = scale_.x * scale_.z;
    f32 vol = 0.0f;

    for (u32 r = 0; r < rows_ - 1; ++r) {
        for (u32 c = 0; c < cols_ - 1; ++c) {
            f32 h00 = height_at(r, c) * scale_.y;
            f32 h10 = height_at(r + 1, c) * scale_.y;
            f32 h01 = height_at(r, c + 1) * scale_.y;
            f32 h11 = height_at(r + 1, c + 1) * scale_.y;
            f32 avg = (h00 + h10 + h01 + h11) * 0.25f;
            vol += cell_area * avg;
        }
    }

    return std::abs(vol);
}

auto Heightfield::inertia_tensor(f32 mass) const -> Vec3 {
    (void)mass;
    return Vec3::zero();
}

auto Heightfield::support_point(const Vec3& direction) const -> Vec3 {
    if (rows_ < 1 || cols_ < 1 || heights_.empty()) {
        return Vec3::zero();
    }

    f32 best_dot = -std::numeric_limits<f32>::max();
    Vec3 best_pt = Vec3::zero();

    for (u32 r = 0; r < rows_; ++r) {
        for (u32 c = 0; c < cols_; ++c) {
            Vec3 pt = world_pos(r, c);
            f32 d = Vec3::dot(pt, direction);
            if (d > best_dot) {
                best_dot = d;
                best_pt = pt;
            }
        }
    }

    return best_pt;
}

auto Heightfield::aabb() const -> Aabb {
    if (rows_ < 1 || cols_ < 1 || heights_.empty()) {
        return Aabb(Vec3::zero(), Vec3::zero());
    }

    f32 min_h = std::numeric_limits<f32>::max();
    f32 max_h = -std::numeric_limits<f32>::max();

    for (u32 i = 0; i < rows_ * cols_ && i < static_cast<u32>(heights_.size()); ++i) {
        if (heights_[i] < min_h) min_h = heights_[i];
        if (heights_[i] > max_h) max_h = heights_[i];
    }

    f32 wx = static_cast<f32>(cols_ - 1) * scale_.x;
    f32 wz = static_cast<f32>(rows_ - 1) * scale_.z;

    return Aabb(
        Vec3{0.0f, min_h * scale_.y, 0.0f},
        Vec3{wx, max_h * scale_.y, wz}
    );
}

auto Heightfield::height_at(u32 row, u32 col) const -> f32 {
    u32 idx = row * cols_ + col;
    if (idx >= heights_.size()) {
        return 0.0f;
    }
    return heights_[idx];
}

auto Heightfield::world_pos(u32 row, u32 col) const -> Vec3 {
    return {
        static_cast<f32>(col) * scale_.x,
        height_at(row, col) * scale_.y,
        static_cast<f32>(row) * scale_.z
    };
}

} // namespace okn::physics
