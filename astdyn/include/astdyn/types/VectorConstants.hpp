/**
 * @file VectorConstants.hpp
 * @brief Numerical limits of the vector types (constants only).
 */
#ifndef ASTDYN_TYPES_VECTOR_CONSTANTS_HPP
#define ASTDYN_TYPES_VECTOR_CONSTANTS_HPP

namespace astdyn::types {

/// A vector shorter than this is not normalized (returns the zero vector).
inline constexpr double MIN_NORMALIZABLE_NORM = 1e-18;

}  // namespace astdyn::types

#endif  // ASTDYN_TYPES_VECTOR_CONSTANTS_HPP
