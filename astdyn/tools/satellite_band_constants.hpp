#pragma once
/// Defaults and fixed choices of the satellite_band command line.

#include <array>

namespace satellite_band {

inline constexpr double HOURS_TO_DEG = 15.0;
inline constexpr double SECONDS_PER_HOUR = 3600.0;
inline constexpr double PERCENT = 100.0;
/// Fresnel scale of a main-belt occultation, as quoted by Lallemand et al.
/// 2026.
inline constexpr double DEFAULT_MINIMUM_CHORD_KM = 0.34;
/// (4337) Arecibo: the published orbit sits 2.4 DR4 sigma from the DR4
/// separation; with the sigma doubled it falls inside the band's tail.
inline constexpr double DEFAULT_SIGMA_SCALE = 2.0;
inline constexpr int DEFAULT_STATION_COUNT = 10;
/// Station counts for the coverage curve.
inline constexpr std::array<int, 4> COVERAGE_STATION_COUNTS{5, 10, 20, 30};
/// Negative: take the primary's path uncertainty from the event file.
inline constexpr double FROM_EVENT_SIGMA_KM = -1.0;
/// DR4 gives at most two size solutions per candidate.
inline constexpr int DR4_SIZE_SOLUTIONS = 2;

/// Printed digits: distances, radii and durations, probabilities.
inline constexpr int DISTANCE_DIGITS = 1;
inline constexpr int RADIUS_DIGITS = 2;
inline constexpr int PROBABILITY_DIGITS = 3;
inline constexpr int CHORD_COLUMN_WIDTH = 8;
inline constexpr int JSON_INDENT = 2;

}  // namespace satellite_band
