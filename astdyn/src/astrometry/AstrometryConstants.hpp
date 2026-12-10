#pragma once
/// Fixed choices of the astrometric reduction.

#include "astdyn/core/Constants.hpp"

namespace astdyn::astrometry::reduction {

/// Light-time iterations: five fixed-point steps.
inline constexpr int LIGHT_TIME_ITERATIONS = 5;
inline constexpr double METERS_PER_KM = 1000.0;
/// constants::C_LIGHT is in km/s.
inline constexpr double LIGHT_METERS_PER_DAY =
    constants::C_LIGHT * constants::SECONDS_PER_DAY * METERS_PER_KM;
/// SABA4 never steps below half a day here.
inline constexpr double MIN_SABA4_STEP_DAYS = 0.5;

/// Values as written in the verbose and ASTDYN_LT_DEBUG output.
inline constexpr double DEBUG_METERS_PER_AU = 1.495978707e11;
inline constexpr double VERBOSE_METERS_PER_AU = 1.496e11;
inline constexpr double VERBOSE_PI = 3.14159265;
inline constexpr double DEGREES_PER_HALF_TURN = 180.0;
inline constexpr int DEBUG_PRECISION = 12;

/// Observatory codes that mean "no topocentric offset".
inline constexpr const char* GEOCENTRE_CODE = "500";
inline constexpr const char* BARYCENTRE_CODE = "@ssb";

}  // namespace astdyn::astrometry::reduction
