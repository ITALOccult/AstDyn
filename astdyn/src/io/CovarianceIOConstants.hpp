#pragma once
/// Sizes and tolerances of the covariance readers.

namespace astdyn::io::covariance_io {

/// Independent entries of a symmetric 6x6: its upper triangle.
inline constexpr int UPPER_TRIANGLE_VALUES = 21;

/// Entries of a full 6x6 matrix.
inline constexpr int FULL_MATRIX_VALUES = 36;

/// Relative tolerance of the symmetry check.
inline constexpr double SYMMETRY_TOLERANCE = 1e-12;

}  // namespace astdyn::io::covariance_io
