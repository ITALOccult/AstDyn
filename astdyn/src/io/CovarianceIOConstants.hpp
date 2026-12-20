#pragma once
/// Sizes and tolerances of the covariance readers.

#include <cstddef>

namespace astdyn::io::covariance_io {

/// Independent entries of a symmetric 6x6: its upper triangle.
inline constexpr int UPPER_TRIANGLE_VALUES = 21;

/// Entries of a full 6x6 matrix.
inline constexpr int FULL_MATRIX_VALUES = 36;

/// OrbFit's model 1: area to mass ratio, then Yarkovsky A2 (NGR record).
inline constexpr int ORBFIT_YARKOVSKY_MODEL = 1;
inline constexpr std::size_t ORBFIT_YARKOVSKY_VALUES = 2;
inline constexpr std::size_t ORBFIT_A2_INDEX = 1;
/// OrbFit writes A2 in units of 1e-10 au/day^2.
inline constexpr double ORBFIT_A2_UNIT_AU_D2 = 1.0e-10;
/// 1-based position of A2 among the NGR values (LSP solve-for list).
inline constexpr int ORBFIT_A2_PARAMETER = 2;

/// Relative tolerance of the symmetry check.
inline constexpr double SYMMETRY_TOLERANCE = 1e-12;

}  // namespace astdyn::io::covariance_io
