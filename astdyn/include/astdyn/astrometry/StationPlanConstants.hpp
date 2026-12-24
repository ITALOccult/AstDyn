/**
 * @file StationPlanConstants.hpp
 * @brief Parameters of the search for the best observing stations.
 */
#ifndef ASTDYN_ASTROMETRY_STATION_PLAN_CONSTANTS_HPP
#define ASTDYN_ASTROMETRY_STATION_PLAN_CONSTANTS_HPP

#include <cstdint>

namespace astdyn::astrometry::stations {

inline constexpr int DEFAULT_SCENARIO_COUNT = 10000;
inline constexpr std::uint64_t DEFAULT_SEED = 20261224;

/// Weight of the partial progress towards the goal against the goal itself.
/// It only breaks ties: with a goal of three chords the first two stations
/// leave the probability at zero, and nothing else would say where they go.
inline constexpr double PROGRESS_WEIGHT = 1e-3;

/// Rounds of moving one station at a time; the search stops earlier when no
/// station moves.
inline constexpr int MAX_EXCHANGE_ROUNDS = 50;

/// Smallest gain that counts as an improvement: rounding noise is below it.
inline constexpr double MINIMUM_GAIN = 1e-12;

/// Share of the scenarios left out at each end of the searched band.
inline constexpr double BAND_TAIL = 0.002;

/// Candidate positions per minimum separation.
inline constexpr double POSITIONS_PER_SEPARATION = 10.0;

/// Largest common shift of all the stations tried in one round, in steps of
/// the candidate positions.
inline constexpr int MAX_SHIFT_STEPS = 15;

/// Most candidate positions across the band.
inline constexpr double MAX_POSITIONS = 4000.0;

/// Slack on the minimum separation, against rounding of the grid [km].
inline constexpr double SEPARATION_SLACK_KM = 1e-9;

}  // namespace astdyn::astrometry::stations

#endif  // ASTDYN_ASTROMETRY_STATION_PLAN_CONSTANTS_HPP
