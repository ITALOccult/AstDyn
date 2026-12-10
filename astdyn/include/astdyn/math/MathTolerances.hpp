/**
 * @file MathTolerances.hpp
 * @brief Thresholds below which a quantity is treated as zero.
 */
#ifndef ASTDYN_MATH_MATH_TOLERANCES_HPP
#define ASTDYN_MATH_MATH_TOLERANCES_HPP

namespace astdyn::math {

/// Determinant, singular value or standard deviation treated as zero.
inline constexpr double SINGULARITY_THRESHOLD = 1e-15;

}  // namespace astdyn::math

#endif  // ASTDYN_MATH_MATH_TOLERANCES_HPP
