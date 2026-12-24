/**
 * @file ShadowTrackConstants.hpp
 * @brief Parameters of the geometry of a shadow track on the ground.
 */
#ifndef ASTDYN_ASTROMETRY_SHADOW_TRACK_CONSTANTS_HPP
#define ASTDYN_ASTROMETRY_SHADOW_TRACK_CONSTANTS_HPP

namespace astdyn::astrometry::shadow_track {

/// Hours searched on each side of the reference time.
inline constexpr double SEARCH_HALF_WINDOW_H = 3.0;

/// Steps of the search for the crossing of a meridian.
inline constexpr int MERIDIAN_STEPS = 720;
inline constexpr int BISECTION_STEPS = 40;

/// Iterations of the closest approach to a site and of the star direction;
/// both contract by a factor of a hundred or more per step.
inline constexpr int SITE_ITERATIONS = 12;
inline constexpr int DIRECTION_ITERATIONS = 6;

/// Interval for the velocity of the shadow seen from a site [h].
inline constexpr double VELOCITY_STEP_H = 1e-4;

/// Coefficients of the derivative of the cubic motion.
inline constexpr double CUBIC_RATE_FACTOR = 3.0;

/// A crossing is not looked for across the antipodal meridian [deg].
inline constexpr double MAX_LONGITUDE_GAP_DEG = 90.0;
inline constexpr double FULL_TURN_DEG = 360.0;

inline constexpr double HOURS_PER_DAY = 24.0;
inline constexpr double METRES_PER_KM = 1000.0;

}  // namespace astdyn::astrometry::shadow_track

#endif  // ASTDYN_ASTROMETRY_SHADOW_TRACK_CONSTANTS_HPP
