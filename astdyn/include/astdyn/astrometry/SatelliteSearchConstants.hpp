/**
 * @file SatelliteSearchConstants.hpp
 * @brief Parameters of the Monte Carlo satellite search region.
 */
#ifndef ASTDYN_ASTROMETRY_SATELLITE_SEARCH_CONSTANTS_HPP
#define ASTDYN_ASTROMETRY_SATELLITE_SEARCH_CONSTANTS_HPP

namespace astdyn::astrometry::satellite {

/// Truncated-normal draws give up after this many rejections and clamp.
inline constexpr int SEPARATION_MAX_REJECTIONS = 64;

/// Fraction of a normal distribution within 1 sigma.
inline constexpr double QUANTILE_68 = 0.6827;

/// Fraction of a normal distribution within 2 sigma.
inline constexpr double QUANTILE_95 = 0.9545;

/// Quantile of the median.
inline constexpr double MEDIAN_QUANTILE = 0.5;

/// With two separation intervals, each is drawn with this probability.
inline constexpr double INTERVAL_CHOICE_PROBABILITY = 0.5;

/// Above this |z| of the orbit pole the in-plane basis is built from x
/// instead of z, to avoid a near-parallel cross product.
inline constexpr double POLE_HELPER_SWITCH_Z = 0.9;

}  // namespace astdyn::astrometry::satellite

#endif  // ASTDYN_ASTROMETRY_SATELLITE_SEARCH_CONSTANTS_HPP
