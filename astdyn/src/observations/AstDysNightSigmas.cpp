/**
 * @file AstDysNightSigmas.cpp
 * @brief Station sigmas of the .rwo observations, night factor removed.
 */
#include "astdyn/observations/AstDysNightSigmas.hpp"

#include <cmath>

#include "astdyn/observations/ObservingNight.hpp"

namespace astdyn::observations {

namespace {

bool is_from_rwo(const OpticalObservation& obs) {
    return obs.astdys_selected.has_value() && !obs.radec_covariance_arcsec2;
}

std::vector<OpticalObservation> rwo_observations(
    const std::vector<OpticalObservation>& observations) {
    std::vector<OpticalObservation> rwo;
    for (const auto& obs : observations)
        if (is_from_rwo(obs)) rwo.push_back(obs);
    return rwo;
}

void divide_sigmas(OpticalObservation& obs, double divisor) {
    obs.sigma_ra = astrometry::Angle::from_rad(obs.sigma_ra.to_rad() / divisor);
    obs.sigma_dec =
        astrometry::Angle::from_rad(obs.sigma_dec.to_rad() / divisor);
}

}  // namespace

int remove_astdys_night_factor(std::vector<OpticalObservation>& observations) {
    const auto per_night = observations_per_night(
        rwo_observations(observations), NightClock::UTC_DAY);
    int divided = 0;
    for (auto& obs : observations) {
        if (!is_from_rwo(obs)) continue;
        const auto key = night_of({obs.observatory_code, obs.time.mjd()},
                                  NightClock::UTC_DAY);
        const int count = per_night.at(key);
        if (count < 2) continue;
        divide_sigmas(obs, std::sqrt(static_cast<double>(count)));
        ++divided;
    }
    return divided;
}

}  // namespace astdyn::observations
