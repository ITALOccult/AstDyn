#pragma once
/// Angle units and sexagesimal formats of the sky types.

namespace astdyn::astrometry::sky_units {

inline constexpr double ARCSEC_PER_DEGREE = 3600.0;
inline constexpr double MAS_PER_ARCSEC = 1000.0;
inline constexpr double MAS_PER_DEGREE = 3600000.0;
inline constexpr double DEGREES_PER_HOUR = 15.0;
/// Minutes per hour or degree, seconds per minute.
inline constexpr double SEXAGESIMAL_BASE = 60.0;

/// Printed width and decimals of "HH MM SS.sss" and "+DD MM SS.ss".
inline constexpr int RA_SECONDS_WIDTH = 6;
inline constexpr int RA_SECONDS_DECIMALS = 3;
inline constexpr int DEC_SECONDS_WIDTH = 5;

/// Below this length [SI] a vector has no direction.
inline constexpr double NULL_VECTOR_SI = 1e-12;

}  // namespace astdyn::astrometry::sky_units
