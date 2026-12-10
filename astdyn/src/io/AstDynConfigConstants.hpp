#pragma once
/// Layout of the .oef and .rwo files read and written by AstDynConfig.

#include <cstddef>

namespace astdyn::config::file_layout {

/// Solar J2 used for the mean <-> osculating conversion: negligible for
/// heliocentric orbits, applied for consistency with the Fortran tools.
inline constexpr double SUN_J2 = 2e-7;

/// Printed digits of the .oef epoch [MJD], of a [AU] and e, of the angles
/// [deg].
inline constexpr int OEF_EPOCH_DIGITS = 6;
inline constexpr int OEF_SHAPE_DIGITS = 9;
inline constexpr int OEF_ANGLE_DIGITS = 6;

/// Shorter .rwo lines are skipped.
inline constexpr std::size_t RWO_MIN_LINE_LENGTH = 80;
/// The declination field ends at this column.
inline constexpr std::size_t RWO_MIN_PARSED_LENGTH = 114;
/// Weights and residuals follow this column.
inline constexpr std::size_t RWO_EXTENDED_START = 80;

/// Fields of a .rwo line: first column (from 0) and width.
inline constexpr std::size_t RWO_DESIGNATION_WIDTH = 12;
inline constexpr std::size_t RWO_DISCOVERY_COLUMN = 15;
inline constexpr std::size_t RWO_DATE_START = 17;
inline constexpr std::size_t RWO_DATE_WIDTH = 17;
inline constexpr std::size_t RWO_RA_START = 50;
inline constexpr std::size_t RWO_RA_WIDTH = 12;
inline constexpr std::size_t RWO_DEC_START = 103;
inline constexpr std::size_t RWO_DEC_WIDTH = 12;

/// Sexagesimal right ascension and declination to degrees.
inline constexpr double DEG_PER_HOUR = 15.0;
inline constexpr double DEG_PER_TIME_MINUTE = 0.25;
inline constexpr double DEG_PER_TIME_SECOND = 15.0 / 3600.0;
inline constexpr double ARCMIN_PER_DEG = 60.0;
inline constexpr double ARCSEC_PER_DEG = 3600.0;

/// Uncertainty given to every .rwo observation [arcsec].
inline constexpr double RWO_DEFAULT_SIGMA_ARCSEC = 0.5;

/// Written .rwo extension: digits, weight and residual widths.
inline constexpr int RWO_EXTENSION_DIGITS = 2;
inline constexpr int RWO_WEIGHT_WIDTH = 6;
inline constexpr int RWO_RESIDUAL_WIDTH = 8;

}  // namespace astdyn::config::file_layout
