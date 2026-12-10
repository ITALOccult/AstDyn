#ifndef ASTDYN_OBSERVATIONS_OBSERVATORY_CONSTANTS_HPP
#define ASTDYN_OBSERVATIONS_OBSERVATORY_CONSTANTS_HPP

// WGS84 ellipsoid and the column layout of the MPC ObsCodes.txt file.
// Values only, no functions.

#include <cstddef>

namespace astdyn::observations::obscodes {

constexpr double WGS84_A = 6378137.0;            // Semi-major axis [m]
constexpr double WGS84_F = 1.0 / 298.257223563;  // Flattening

// MPC ObsCodes.txt (0-based): code 0-2, longitude 4-12 (ddd.ddddd),
// rho cos phi' 13-20, rho sin phi' 21-29, name from 30
constexpr std::size_t CODE_LENGTH = 3;
constexpr std::size_t LONGITUDE_START = 4;
constexpr std::size_t LONGITUDE_WIDTH = 9;
constexpr std::size_t RHO_COS_START = 13;
constexpr std::size_t RHO_COS_WIDTH = 8;
constexpr std::size_t RHO_SIN_START = 21;
constexpr std::size_t RHO_SIN_WIDTH = 9;
constexpr std::size_t NAME_START = 30;
constexpr std::size_t MIN_LINE_LENGTH = 30;

}  // namespace astdyn::observations::obscodes

#endif  // ASTDYN_OBSERVATIONS_OBSERVATORY_CONSTANTS_HPP
