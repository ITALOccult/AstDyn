#pragma once
/// The ecliptic state of an orbit in the frame the propagator integrates in.

#include <type_traits>

#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/core/physics_state.hpp"

namespace astdyn {

template <typename Frame>
inline physics::CartesianStateTyped<Frame> state_in_frame(
    const physics::CartesianStateTyped<core::ECLIPJ2000>& s) {
    if constexpr (std::is_same_v<Frame, core::ECLIPJ2000>) {
        return s;
    } else {
        using coordinates::ReferenceFrame;
        auto pos_f = ReferenceFrame::transform_pos<core::ECLIPJ2000, Frame>(
            s.position, s.epoch);
        auto vel_f = ReferenceFrame::transform_vel<core::ECLIPJ2000, Frame>(
            s.position, s.velocity, s.epoch);
        return physics::CartesianStateTyped<Frame>(s.epoch, pos_f, vel_f,
                                                   s.gm);
    }
}

}  // namespace astdyn
