#pragma once
/// Fixed choices of the Gauss initial orbit determination.

#include "astdyn/core/Constants.hpp"

namespace astdyn::orbit_determination::gauss_iod {

/// Metres per AU, as written in the debug output.
inline constexpr double DEBUG_METERS_PER_AU = 1.495978707e11;
/// to_eigen_si() is in metres, constants::AU in km: dividing by AU alone
/// left the observer vectors 1000 times too large (IOD on real (203)
/// Pompeja observations gave a = -1e-6 AU, e = 1.8e9).
inline constexpr double METERS_PER_AU = constants::AU * 1000.0;
/// Coefficient of the cubic term of the f and g series.
inline constexpr double ONE_SIXTH = 1.0 / 6.0;
/// Starting guess of the middle slant range [AU].
inline constexpr double INITIAL_RHO2_AU = 1.0;
/// Below this the three lines of sight are coplanar.
inline constexpr double MIN_TRIPLE_PRODUCT = 1e-8;
/// Heliocentric distances below this [AU] are not physical.
inline constexpr double MIN_HELIOCENTRIC_DISTANCE_AU = 0.01;
/// BUG-3: an absolute 1e-15 is near machine epsilon; the threshold is
/// relative, with an absolute floor.
inline constexpr double RELATIVE_DETERMINANT_THRESHOLD = 1e-10;
inline constexpr double MIN_DETERMINANT = 1e-12;
/// Guard against overflow in the slant-range formulas.
inline constexpr double MAX_LAGRANGE_COEFFICIENT = 1e10;
/// Middle-observation search: larger than any arc [days].
inline constexpr double NO_CENTRE_DISTANCE_DAYS = 1e9;

}  // namespace astdyn::orbit_determination::gauss_iod
