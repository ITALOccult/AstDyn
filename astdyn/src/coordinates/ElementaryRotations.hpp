/**
 * @file ElementaryRotations.hpp
 * @brief Elementary rotations, SOFA convention (they act on coordinates).
 *
 * Untagged on purpose: they are building blocks, never exposed.
 */
#ifndef ASTDYN_COORDINATES_ELEMENTARY_ROTATIONS_HPP
#define ASTDYN_COORDINATES_ELEMENTARY_ROTATIONS_HPP

#include <Eigen/Dense>
#include <cmath>

namespace astdyn::coordinates::rotations {

inline Eigen::Matrix3d Rx(double a) {
    double s = std::sin(a), c = std::cos(a);
    Eigen::Matrix3d m;
    m << 1, 0, 0, 0, c, s, 0, -s, c;
    return m;
}
inline Eigen::Matrix3d Ry(double a) {
    double s = std::sin(a), c = std::cos(a);
    Eigen::Matrix3d m;
    m << c, 0, -s, 0, 1, 0, s, 0, c;
    return m;
}
inline Eigen::Matrix3d Rz(double a) {
    double s = std::sin(a), c = std::cos(a);
    Eigen::Matrix3d m;
    m << c, s, 0, -s, c, 0, 0, 0, 1;
    return m;
}

}  // namespace astdyn::coordinates::rotations

#endif  // ASTDYN_COORDINATES_ELEMENTARY_ROTATIONS_HPP
