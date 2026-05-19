#include <okn/physics/ccd/ccd_dispatch.hpp>

#include <algorithm>

namespace okn::physics {

CcdDispatch::CcdDispatch(const CcdConfig& config)
    : config_(config)
    , toi_(config)
{
}

CcdDispatch::~CcdDispatch() = default;

auto CcdDispatch::register_body(u32 id, const Vec3& pos, const Vec3& vel, bool ccd_needed) -> void
{
    CcdBody body;
    body.body_id = id;
    body.position = pos;
    body.velocity = vel;
    body.needs_ccd = ccd_needed;
    bodies_.push_back(body);
}

auto CcdDispatch::unregister_body(u32 id) -> void
{
    bodies_.erase(
        std::remove_if(bodies_.begin(), bodies_.end(),
                       [id](const CcdBody& b) { return b.body_id == id; }),
        bodies_.end());
}

auto CcdDispatch::update_body(u32 id, const Vec3& pos, const Vec3& vel) -> void
{
    CcdBody* body = find_body(id);
    if (body != nullptr) {
        body->position = pos;
        body->velocity = vel;
    }
}

auto CcdDispatch::find_collisions(float dt) -> std::vector<CcdPair>
{
    pairs_.clear();

    if (config_.mode == CcdMode::kNone) {
        return pairs_;
    }

    const std::size_t n = bodies_.size();
    for (std::size_t i = 0; i < n; ++i) {
        if (!bodies_[i].needs_ccd) {
            continue;
        }
        for (std::size_t j = i + 1; j < n; ++j) {
            if (!bodies_[j].needs_ccd) {
                continue;
            }
            const Vec3 vel_a{
                bodies_[i].velocity.x * dt,
                bodies_[i].velocity.y * dt,
                bodies_[i].velocity.z * dt
            };
            const Vec3 vel_b{
                bodies_[j].velocity.x * dt,
                bodies_[j].velocity.y * dt,
                bodies_[j].velocity.z * dt
            };

            CcdPair pair;
            pair.body_a = bodies_[i].body_id;
            pair.body_b = bodies_[j].body_id;
            pair.toi = 1.0f;
            pairs_.push_back(pair);
        }
    }

    return pairs_;
}

auto CcdDispatch::find_body(u32 id) -> CcdBody*
{
    for (auto& body : bodies_) {
        if (body.body_id == id) {
            return &body;
        }
    }
    return nullptr;
}

} // namespace okn::physics
