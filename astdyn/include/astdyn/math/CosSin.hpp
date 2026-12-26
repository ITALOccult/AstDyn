/**
 * @file CosSin.hpp
 * @brief Cosine and sine of one angle, kept together.
 */
#ifndef ASTDYN_MATH_COS_SIN_HPP
#define ASTDYN_MATH_COS_SIN_HPP

#include <cmath>

namespace astdyn::math {

/// Cosine and sine of the same angle.
struct CosSin {
    double cos = 1.0;
    double sin = 0.0;
};

/// Cosine and sine of @p angle_rad.
[[nodiscard]] inline CosSin cos_sin(double angle_rad) {
    return {std::cos(angle_rad), std::sin(angle_rad)};
}

}  // namespace astdyn::math

#endif  // ASTDYN_MATH_COS_SIN_HPP
