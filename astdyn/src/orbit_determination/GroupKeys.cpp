/**
 * @file GroupKeys.cpp
 * @brief Group and block of each observation; its residual in the fit.
 */
#include <algorithm>
#include <limits>

#include "GroupWeightingParts.hpp"
#include "astdyn/observations/ObservingNight.hpp"
#include "astdyn/observations/StationWeightTable.hpp"
#include "astdyn/orbit_determination/GroupWeightingConstants.hpp"

namespace astdyn::orbit_determination::group_weighting {

namespace {

using observations::OpticalObservation;
using Observations = std::vector<OpticalObservation>;

bool is_tess(const OpticalObservation& obs) {
    return obs.observatory_code == TESS_STATION;
}

std::vector<size_t> tess_in_time_order(const Observations& obs) {
    std::vector<size_t> tess;
    for (size_t i = 0; i < obs.size(); ++i)
        if (is_tess(obs[i])) tess.push_back(i);
    std::sort(tess.begin(), tess.end(), [&obs](size_t a, size_t b) {
        return obs[a].time.mjd() < obs[b].time.mjd();
    });
    return tess;
}

/// Sector of each TESS observation (-1 for the others): a pause longer than
/// SECTOR_GAP_DAYS starts a new one.
std::vector<int> tess_sectors(const Observations& obs) {
    std::vector<int> sector(obs.size(), -1);
    int current = -1;
    double last_mjd = -std::numeric_limits<double>::infinity();
    for (const size_t i : tess_in_time_order(obs)) {
        if (obs[i].time.mjd() - last_mjd > SECTOR_GAP_DAYS) ++current;
        sector[i] = current;
        last_mjd = obs[i].time.mjd();
    }
    return sector;
}

ObservationKeys keys_of(const OpticalObservation& obs, int sector) {
    const std::string& station = obs.observatory_code;
    if (sector >= 0) {
        const std::string key = station + "#S" + std::to_string(sector);
        return {key, station, key};
    }
    const double mjd = obs.time.mjd();
    const auto night = observations::night_of(
        {station, mjd}, observations::NightClock::LOCAL_NIGHT);
    return {station + "#" + std::to_string(observations::year_of(mjd)),
            station, station + "#N" + std::to_string(night.second)};
}

}  // namespace

std::vector<ObservationKeys> keys_of_all(const Observations& obs) {
    const auto sectors = tess_sectors(obs);
    std::vector<ObservationKeys> keys;
    for (size_t i = 0; i < obs.size(); ++i)
        keys.push_back(keys_of(obs[i], sectors[i]));
    return keys;
}

std::vector<int> matched_residuals(
    const Observations& obs,
    const std::vector<ObservationResidual>& residuals) {
    std::multimap<std::pair<std::string, double>, int> by_place;
    for (int i = 0; i < static_cast<int>(residuals.size()); ++i)
        by_place.emplace(std::make_pair(residuals[i].observatory_code,
                                        residuals[i].time.mjd()),
                         i);
    std::vector<int> match(obs.size(), -1);
    for (size_t i = 0; i < obs.size(); ++i) {
        const auto found =
            by_place.find({obs[i].observatory_code, obs[i].time.mjd()});
        if (found == by_place.end()) continue;
        match[i] = found->second;
        by_place.erase(found);
    }
    return match;
}

}  // namespace astdyn::orbit_determination::group_weighting
