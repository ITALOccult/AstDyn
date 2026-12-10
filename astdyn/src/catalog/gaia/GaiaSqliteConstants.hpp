/**
 * @file GaiaSqliteConstants.hpp
 * @brief Layout of the local SQLite star catalog and the cone-query box.
 */
#ifndef IOC_GAIA_SQLITE_CONSTANTS_HPP
#define IOC_GAIA_SQLITE_CONSTANTS_HPP

namespace ioc::gaia::sqlite_layout {

/// Columns of "SELECT * FROM stars".
inline constexpr int SOURCE_ID_COLUMN = 0;
inline constexpr int RA_COLUMN = 1;
inline constexpr int DEC_COLUMN = 2;
inline constexpr int PMRA_COLUMN = 3;
inline constexpr int PMDEC_COLUMN = 4;
inline constexpr int PARALLAX_COLUMN = 5;
inline constexpr int MAGNITUDE_COLUMN = 6;
inline constexpr int RUWE_COLUMN = 7;
inline constexpr int NAME_COLUMN = 8;
inline constexpr int HD_COLUMN = 12;
inline constexpr int HIP_COLUMN = 13;
inline constexpr int SAO_COLUMN = 14;

/// Degrees in half a turn (radians conversion) and in a full turn.
inline constexpr double HALF_TURN_DEG = 180.0;
inline constexpr double FULL_TURN_DEG = 360.0;
inline constexpr double POLE_DEC_DEG = 90.0;

/// 1/cos(dec) is capped: near the poles the box covers every RA.
inline constexpr double MIN_COS_DEC = 1e-6;

/// Margin for the R*Tree cells that straddle the edge of the box.
inline constexpr double RTREE_PAD_DEG = 0.3;

/// Polar queries read a whole declination band, rounded to this step.
inline constexpr double POLAR_BAND_STEP_DEG = 0.5;

}  // namespace ioc::gaia::sqlite_layout

#endif  // IOC_GAIA_SQLITE_CONSTANTS_HPP
