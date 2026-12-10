/**
 * @file ChebyshevDefaults.hpp
 * @brief Default values of the Chebyshev ephemerides (constants only).
 */
#ifndef ASTDYN_ASTROMETRY_CHEBYSHEV_DEFAULTS_HPP
#define ASTDYN_ASTROMETRY_CHEBYSHEV_DEFAULTS_HPP

namespace astdyn::astrometry {

/// Degree of the Chebyshev polynomials fitted to each segment.
inline constexpr int DEFAULT_CHEBYSHEV_DEGREE = 12;

/// Half the span of a daily segment [days].
inline constexpr double DAILY_SEGMENT_HALF_SPAN_DAYS = 0.5;

/// Diameter assumed for a body whose diameter is unknown [km].
inline constexpr double DEFAULT_BODY_DIAMETER_KM = 100.0;

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_CHEBYSHEV_DEFAULTS_HPP
