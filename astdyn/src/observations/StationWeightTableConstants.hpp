#pragma once
/// Layout of the station weight table file.

namespace astdyn::observations::station_table {

/// First line: the kind of file and the version of its layout.
inline constexpr const char* FILE_KIND = "astdyn-station-weights";
inline constexpr int FILE_VERSION = 1;
inline constexpr const char* CELL_TAG = "cell";
inline constexpr const char* OBJECT_TAG = "object";
inline constexpr char COMMENT = '#';
/// Sums to 1e-6 arcsec^2; times to 1e-9 day, finer than any record, so the
/// last observation counted is not counted again.
inline constexpr int SUM_DECIMALS = 6;
inline constexpr int MJD_DECIMALS = 9;

}  // namespace astdyn::observations::station_table
