/**
 * @file ObservingNight.hpp
 * @brief The night of an observation: the batch of one observatory whose
 *        errors are shared (catalogue zone, timing, reduction).
 */
#ifndef ASTDYN_OBSERVATIONS_OBSERVING_NIGHT_HPP
#define ASTDYN_OBSERVATIONS_OBSERVING_NIGHT_HPP

#include <map>
#include <string>
#include <utility>
#include <vector>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations {

/// How the observations of one station are cut into nights.
enum class NightClock {
    UTC_DAY,     ///< one UTC date, as AstDyS counts them in its .rwo sigmas
    LOCAL_NIGHT  ///< noon to noon in the observatory's local solar time
};

/// One station, one night.
using NightKey = std::pair<std::string, long>;

/// Where and when an observation was made, as the night grouping needs it.
struct ObservingTime {
    std::string station;
    double mjd_utc = 0.0;
};

/**
 * @brief The night of an observation. LOCAL_NIGHT uses the observatory's
 *        longitude; a station not in ObservatoryDatabase (or a spacecraft)
 *        falls back to the UTC day.
 */
NightKey night_of(const ObservingTime& when, NightClock clock);

/// Observations of each station and night in @p observations.
std::map<NightKey, int> observations_per_night(
    const std::vector<OpticalObservation>& observations, NightClock clock);

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_OBSERVING_NIGHT_HPP
