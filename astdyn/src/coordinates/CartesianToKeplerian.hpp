/**
 * @file CartesianToKeplerian.hpp
 * @brief Keplerian elements of a Cartesian state (internal).
 */
#ifndef ASTDYN_SRC_COORDINATES_CARTESIAN_TO_KEPLERIAN_HPP
#define ASTDYN_SRC_COORDINATES_CARTESIAN_TO_KEPLERIAN_HPP

#include "astdyn/coordinates/KeplerianElements.hpp"

namespace astdyn::coordinates {

/**
 * @brief Elements of a Cartesian state, angles normalized to [0, 2π)
 *        (Vallado).
 */
KeplerianElementValues keplerian_values_of(const CartesianState& state);

}  // namespace astdyn::coordinates

#endif  // ASTDYN_SRC_COORDINATES_CARTESIAN_TO_KEPLERIAN_HPP
