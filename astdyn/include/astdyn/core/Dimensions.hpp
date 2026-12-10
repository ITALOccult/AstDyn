/**
 * @file Dimensions.hpp
 * @brief Sizes of the vectors and matrices used across AstDyn (constants only).
 */
#ifndef ASTDYN_CORE_DIMENSIONS_HPP
#define ASTDYN_CORE_DIMENSIONS_HPP

namespace astdyn {

/// Cartesian components of a position or of a velocity.
inline constexpr int SPACE_DIMENSIONS = 3;

/// Elements of a 3x3 matrix stored row by row.
inline constexpr int MATRIX3_ELEMENTS = SPACE_DIMENSIONS * SPACE_DIMENSIONS;

/// Components of a state vector (position and velocity).
inline constexpr int STATE_SIZE = 6;

/// State vector followed by its 6x6 state transition matrix.
inline constexpr int STATE_WITH_STM_SIZE = STATE_SIZE + STATE_SIZE * STATE_SIZE;

/// Gaia five-parameter astrometric solution (alpha*, delta, parallax,
/// pmra*, pmdec).
inline constexpr int ASTROMETRIC_PARAMETERS = 5;

/// Observations used by an initial orbit determination (Gauss, Gooding).
inline constexpr int IOD_OBSERVATIONS = 3;

/// Index of the longitude of the ascending node in the Keplerian element
/// array (a, e, i, Omega, omega, M).
inline constexpr int ASCENDING_NODE_INDEX = 3;

/// Index of the argument of periapsis in the Keplerian element array.
inline constexpr int PERIAPSIS_ARGUMENT_INDEX = 4;

/// Index of the mean anomaly in the Keplerian element array
/// (a, e, i, Omega, omega, M).
inline constexpr int MEAN_ANOMALY_INDEX = 5;

/// Indices of p = tan(i/2) sin(Omega), q = tan(i/2) cos(Omega) and the mean
/// longitude in the equinoctial element array (a, h, k, p, q, lambda).
inline constexpr int EQUINOCTIAL_P_INDEX = 3;
inline constexpr int EQUINOCTIAL_Q_INDEX = 4;
inline constexpr int MEAN_LONGITUDE_INDEX = 5;

}  // namespace astdyn

#endif  // ASTDYN_CORE_DIMENSIONS_HPP
