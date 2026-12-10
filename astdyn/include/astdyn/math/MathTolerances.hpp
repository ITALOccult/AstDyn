/**
 * @file MathTolerances.hpp
 * @brief Thresholds treated as zero and sizes of small fits.
 */
#ifndef ASTDYN_MATH_MATH_TOLERANCES_HPP
#define ASTDYN_MATH_MATH_TOLERANCES_HPP

namespace astdyn::math {

/// Determinant, singular value or standard deviation treated as zero.
inline constexpr double SINGULARITY_THRESHOLD = 1e-15;

/// Coefficients of a quadratic fit (c0, c1, c2).
inline constexpr int QUADRATIC_COEFFICIENTS = 3;

}  // namespace astdyn::math

#endif  // ASTDYN_MATH_MATH_TOLERANCES_HPP
