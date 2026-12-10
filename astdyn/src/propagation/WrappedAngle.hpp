/**
 * @file WrappedAngle.hpp
 * @brief Angles reduced to [0, 2π) and to (-π, π] (internal).
 */
#ifndef ASTDYN_SRC_PROPAGATION_WRAPPED_ANGLE_HPP
#define ASTDYN_SRC_PROPAGATION_WRAPPED_ANGLE_HPP

#include <cmath>

#include "astdyn/core/Constants.hpp"

namespace astdyn::propagation {

/** @brief Angle reduced to [0, 2π). */
inline double wrapped_two_pi(double angle) {
    double wrapped = std::fmod(angle, constants::TWO_PI);
    if (wrapped < 0.0) wrapped += constants::TWO_PI;
    return wrapped;
}

/** @brief target - current reduced to [-π, π]. */
inline double angle_difference(double target, double current) {
    double difference = target - current;
    while (difference > constants::PI) difference -= constants::TWO_PI;
    while (difference < -constants::PI) difference += constants::TWO_PI;
    return difference;
}

}  // namespace astdyn::propagation

#endif  // ASTDYN_SRC_PROPAGATION_WRAPPED_ANGLE_HPP
