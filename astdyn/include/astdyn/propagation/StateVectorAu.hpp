/**
 * @file StateVectorAu.hpp
 * @brief Conversion of ECLIPJ2000 position and velocity to and from the
 *        [AU, AU/day] state vector integrated by the multi-body propagators.
 */
#ifndef ASTDYN_PROPAGATION_STATE_VECTOR_AU_HPP
#define ASTDYN_PROPAGATION_STATE_VECTOR_AU_HPP

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/core/physics_state.hpp"

#include <Eigen/Dense>

namespace astdyn::propagation {

using PositionEcliptic = math::Vector3<core::ECLIPJ2000, physics::Distance>;
using VelocityEcliptic = math::Vector3<core::ECLIPJ2000, physics::Velocity>;
using StateVectorAu = Eigen::Matrix<double, STATE_SIZE, 1>;

/// Position [AU] followed by velocity [AU/day].
inline StateVectorAu state_vector_au(const PositionEcliptic& position,
                                     const VelocityEcliptic& velocity) {
    StateVectorAu y;
    y << physics::Distance::from_si(position.x_si()).to_au(),
        physics::Distance::from_si(position.y_si()).to_au(),
        physics::Distance::from_si(position.z_si()).to_au(),
        physics::Velocity::from_si(velocity.x_si()).to_au_d(),
        physics::Velocity::from_si(velocity.y_si()).to_au_d(),
        physics::Velocity::from_si(velocity.z_si()).to_au_d();
    return y;
}

/// Position stored in the first half of @p y [AU].
inline PositionEcliptic position_from_au(const StateVectorAu& y) {
    return PositionEcliptic::from_si(physics::Distance::from_au(y(0)).to_m(),
                                     physics::Distance::from_au(y(1)).to_m(),
                                     physics::Distance::from_au(y(2)).to_m());
}

/// Velocity stored in the second half of @p y [AU/day].
inline VelocityEcliptic velocity_from_au(const StateVectorAu& y) {
    return VelocityEcliptic::from_si(
        physics::Velocity::from_au_d(y(SPACE_DIMENSIONS)).to_ms(),
        physics::Velocity::from_au_d(y(SPACE_DIMENSIONS + 1)).to_ms(),
        physics::Velocity::from_au_d(y(SPACE_DIMENSIONS + 2)).to_ms());
}

/// Copy of @p initial (name, gm) moved to the state stored at @p y.
template <class BodyState>
BodyState body_state_from_au(const BodyState& initial, const StateVectorAu& y) {
    BodyState moved = initial;
    moved.position = position_from_au(y);
    moved.velocity = velocity_from_au(y);
    return moved;
}

}  // namespace astdyn::propagation

#endif  // ASTDYN_PROPAGATION_STATE_VECTOR_AU_HPP
