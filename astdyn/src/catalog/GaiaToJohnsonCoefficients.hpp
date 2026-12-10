/**
 * @file GaiaToJohnsonCoefficients.hpp
 * @brief Gaia to Johnson-Cousins transformation, Riello et al. (2021)
 * (constants only).
 */
#ifndef ASTDYN_SRC_CATALOG_GAIATOJOHNSONCOEFFICIENTS_HPP
#define ASTDYN_SRC_CATALOG_GAIATOJOHNSONCOEFFICIENTS_HPP

#include <array>

namespace astdyn::catalog::gaia_to_johnson {

// Riello et al. (2021), table C.2: G - X = sum c_i (BP-RP)^i.
constexpr std::array<double, 4> G_MINUS_V_COEFFS = {-0.02704, 0.01424, -0.2156,
                                                    0.01426};
constexpr std::array<double, 5> G_MINUS_R_COEFFS = {-0.02275, 0.3961, -0.1243,
                                                    -0.01396, 0.003775};

constexpr double BP_RP_MIN_MAG = -0.5;
constexpr double BP_RP_MAX_V_MAG = 5.0;
constexpr double BP_RP_MAX_R_MAG = 2.75;

}  // namespace astdyn::catalog::gaia_to_johnson

#endif  // ASTDYN_SRC_CATALOG_GAIATOJOHNSONCOEFFICIENTS_HPP
