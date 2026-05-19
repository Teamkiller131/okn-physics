#include <okn/physics/detection/contact_manifold.hpp>
#include <algorithm>

namespace okn::physics {

auto ContactManifold::add_contact(const ContactPoint& cp) -> void {
    if (points.size() < kMaxContacts) {
        points.push_back(cp);
        return;
    }

    usize worst_idx = 0;
    f32 worst_pen = points[0].penetration;
    for (usize i = 1; i < points.size(); ++i) {
        if (points[i].penetration < worst_pen) {
            worst_pen = points[i].penetration;
            worst_idx = i;
        }
    }

    if (cp.penetration > worst_pen) {
        points[worst_idx] = cp;
    }
}

} // namespace okn::physics
