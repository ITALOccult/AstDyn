/**
 * @file Observation.cpp
 * @brief Implementation of observation utilities
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 */

#include "astdyn/observations/Observation.hpp"
#include "astdyn/observations/ObservationNames.hpp"
#include <algorithm>
#include <stdexcept>

namespace astdyn {
namespace observations {

void ObservationSet::sortByTime() {
    std::sort(observations.begin(), observations.end(),
              [](const Observation& a, const Observation& b) {
                  return a.getEpoch().mjd() < b.getEpoch().mjd();
              });
}

time::TimeDuration ObservationSet::getTimeSpan() const {
    if (observations.empty()) return time::TimeDuration::from_seconds(0.0);

    time::EpochUTC min_epoch = observations.front().getEpoch();
    time::EpochUTC max_epoch = observations.front().getEpoch();

    for (const auto& obs : observations) {
        time::EpochUTC epoch = obs.getEpoch();
        if (epoch < min_epoch) min_epoch = epoch;
        if (epoch > max_epoch) max_epoch = epoch;
    }

    return max_epoch - min_epoch;
}

std::vector<OpticalObservation> ObservationSet::getOpticalObservations() const {
    std::vector<OpticalObservation> result;
    for (const auto& obs : observations) {
        if (obs.optical) {
            result.push_back(*obs.optical);
        }
    }
    return result;
}

std::vector<RadarObservation> ObservationSet::getRadarObservations() const {
    std::vector<RadarObservation> result;
    for (const auto& obs : observations) {
        if (obs.radar) {
            result.push_back(*obs.radar);
        }
    }
    return result;
}

CatalogCode parseCatalogCode(char code) {
    for (const auto& entry : CATALOG_NAMES)
        if (entry.mpc_code == code) return entry.catalog;
    return CatalogCode::UNKNOWN;
}

std::string catalogCodeToString(CatalogCode code) {
    for (const auto& entry : CATALOG_NAMES)
        if (entry.catalog == code) return entry.name;
    return "Unknown";
}

std::string observationTypeToString(ObservationType type) {
    for (const auto& entry : OBSERVATION_TYPE_NAMES)
        if (entry.type == type) return entry.name;
    return "Unknown";
}

}  // namespace observations
}  // namespace astdyn
