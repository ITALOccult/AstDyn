/**
 * @file ObservingNight.cpp
 * @brief Grouping of the observations of one station by night.
 */
#include "astdyn/observations/ObservingNight.hpp"

#include <cmath>

#include "astdyn/core/Constants.hpp"
#include "astdyn/observations/NightWeightingConstants.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"

namespace astdyn::observations {

namespace {

/// The observatory's east longitude as a fraction of a day, if known.
std::optional<double> longitude_days(const std::string& station) {
    const auto& database = ObservatoryDatabase::getInstance();
    const auto observatory = database.getObservatory(station);
    if (!observatory) return std::nullopt;
    return observatory->longitude / constants::TWO_PI;
}

}  // namespace

NightKey night_of(const ObservingTime& when, NightClock clock) {
    if (clock == NightClock::LOCAL_NIGHT) {
        if (const auto east_days = longitude_days(when.station)) {
            const double local_mjd = when.mjd_utc + *east_days;
            return {when.station,
                    static_cast<long>(std::floor(
                        local_mjd - night_weighting::LOCAL_NOON_DAYS))};
        }
    }
    return {when.station, static_cast<long>(std::floor(when.mjd_utc))};
}

std::map<NightKey, int> observations_per_night(
    const std::vector<OpticalObservation>& observations, NightClock clock) {
    std::map<NightKey, int> count;
    for (const auto& obs : observations)
        ++count[night_of({obs.observatory_code, obs.time.mjd()}, clock)];
    return count;
}

}  // namespace astdyn::observations
