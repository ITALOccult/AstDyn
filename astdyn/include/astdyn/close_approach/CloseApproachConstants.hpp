/**
 * @file CloseApproachConstants.hpp
 * @brief Bodies and default settings of the close approach search
 *        (constants only).
 */
#ifndef ASTDYN_CLOSE_APPROACH_CONSTANTS_HPP
#define ASTDYN_CLOSE_APPROACH_CONSTANTS_HPP

#include "astdyn/core/Constants.hpp"

namespace astdyn::close_approach {

/// constants::AU is in km; the settings are in metres.
inline constexpr double METERS_PER_AU = constants::AU * 1000.0;

/**
 * @brief Type of celestial body for close approach
 */
enum class BodyType {
    MERCURY = 1,
    VENUS = 2,
    EARTH = 3,
    MARS = 4,
    JUPITER = 5,
    SATURN = 6,
    URANUS = 7,
    NEPTUNE = 8,
    MOON = 10
};

/// Detection threshold [AU].
inline constexpr double DEFAULT_DETECTION_DISTANCE_AU = 0.05;
/// Minimum distance for numerical stability [AU].
inline constexpr double DEFAULT_MIN_DISTANCE_AU = 1e-6;
/// Time refinement tolerance [days].
inline constexpr double DEFAULT_TIME_TOLERANCE_DAYS = 1e-6;
/// Maximum iterations of the time refinement.
inline constexpr int DEFAULT_MAX_REFINEMENT_ITERATIONS = 10;

}  // namespace astdyn::close_approach

#endif  // ASTDYN_CLOSE_APPROACH_CONSTANTS_HPP
