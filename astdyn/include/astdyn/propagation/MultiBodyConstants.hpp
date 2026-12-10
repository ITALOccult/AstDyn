/**
 * @file MultiBodyConstants.hpp
 * @brief Coefficients and thresholds of the multi-body dynamics.
 */
#ifndef ASTDYN_PROPAGATION_MULTI_BODY_CONSTANTS_HPP
#define ASTDYN_PROPAGATION_MULTI_BODY_CONSTANTS_HPP

namespace astdyn::propagation {

/// PPN 1PN with beta = gamma = 1: 2(beta + gamma) multiplying mu / r.
inline constexpr double PPN_MU_OVER_R_COEFFICIENT = 4.0;

/// PPN 1PN with beta = gamma = 1: 2(1 + gamma) multiplying (r . v).
inline constexpr double PPN_R_DOT_V_COEFFICIENT = 4.0;

/// Below this separation two bodies do not attract each other [AU].
inline constexpr double MIN_BODY_SEPARATION_AU = 1e-12;

}  // namespace astdyn::propagation

#endif  // ASTDYN_PROPAGATION_MULTI_BODY_CONSTANTS_HPP
