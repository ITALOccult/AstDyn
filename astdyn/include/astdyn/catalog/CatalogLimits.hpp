/**
 * @file CatalogLimits.hpp
 * @brief Defaults and sentinel values of the stellar catalogue queries.
 */
#ifndef ASTDYN_CATALOG_CATALOG_LIMITS_HPP
#define ASTDYN_CATALOG_CATALOG_LIMITS_HPP

#include <cstddef>

namespace astdyn::catalog {

/// Magnitude value the Star type uses for "not measured".
inline constexpr double MISSING_MAGNITUDE = 99.0;

/// Default faint limit of the queries (Gaia G).
inline constexpr double DEFAULT_FAINT_LIMIT_G = 18.0;

/// Default maximum number of stars returned by a corridor query.
inline constexpr std::size_t DEFAULT_CORRIDOR_MAX_RESULTS = 10000;

/// Distance returned by a Chebyshev segment without distance coefficients
/// [AU].
inline constexpr double DEFAULT_SEGMENT_DISTANCE_AU = 2.5;

/// 1 pc = 206264.806 AU.
inline constexpr double PARSEC_IN_AU = 206264.806;

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_CATALOG_LIMITS_HPP
