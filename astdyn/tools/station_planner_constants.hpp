#pragma once
/// Defaults and fixed choices of the station_planner command line.

#include <array>

namespace station_planner {

inline constexpr double HOURS_TO_DEG = 15.0;
inline constexpr double HOURS_PER_DAY = 24.0;
inline constexpr int SECONDS_PER_MINUTE = 60;
inline constexpr int SECONDS_PER_HOUR = 3600;
inline constexpr int SECONDS_PER_DAY = 86400;

/// Fresnel scale of a main-belt occultation, as in satellite_band.
inline constexpr double DEFAULT_MINIMUM_CHORD_KM = 0.34;
/// Closer than a tenth of the smallest body, two chords say the same thing.
inline constexpr double SEPARATION_PER_DIAMETER = 0.1;
inline constexpr int DEFAULT_STATION_COUNT = 5;
/// The final probabilities use this many times the planning scenarios.
inline constexpr int CHECK_SCENARIO_FACTOR = 10;
/// Added to the seed for the check: probabilities measured on the scenarios
/// the plan was fitted to would come out too good.
inline constexpr int CHECK_SEED_SHIFT = 1000;
/// Widening of the DR4 separation sigma, as in satellite_band.
inline constexpr double DR4_SIGMA_SCALE = 2.0;
/// Negative: take the value from the event file.
inline constexpr double FROM_EVENT = -1.0;

/// Numbers of stations tried for the "how many observers" table.
inline constexpr std::array<int, 10> TRIED_COUNTS{1, 2,  3,  4,  6,
                                                  8, 10, 15, 20, 30};

/// Sampling of the lines written to the KML file.
inline constexpr double KML_HALF_WINDOW_H = 1.0;
inline constexpr double KML_STEP_H = 0.002;

inline constexpr int DISTANCE_DIGITS = 1;
inline constexpr int PROBABILITY_DIGITS = 3;
inline constexpr int COORDINATE_DIGITS = 4;
inline constexpr int KML_DIGITS = 6;
inline constexpr int COLUMN_WIDTH = 10;
inline constexpr int NAME_WIDTH = 24;
inline constexpr int JSON_INDENT = 2;

}  // namespace station_planner
