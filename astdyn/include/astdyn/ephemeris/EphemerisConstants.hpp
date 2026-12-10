/**
 * @file EphemerisConstants.hpp
 * @brief Accuracy of the planetary ephemerides (constants only).
 */
#ifndef ASTDYN_EPHEMERIS_EPHEMERIS_CONSTANTS_HPP
#define ASTDYN_EPHEMERIS_EPHEMERIS_CONSTANTS_HPP

namespace astdyn::ephemeris {

/// Nominal accuracy of the JPL DE441 positions [arcsec] (about 1 mas).
inline constexpr double DE441_ACCURACY_ARCSEC = 0.001;

}  // namespace astdyn::ephemeris

#endif  // ASTDYN_EPHEMERIS_EPHEMERIS_CONSTANTS_HPP
