/**
 * @file JackknifeGroups.cpp
 * @brief The group each observation is left out with in the jackknife.
 */
#include <map>
#include <stdexcept>
#include <string>

#include "GroupWeightingParts.hpp"
#include "astdyn/orbit_determination/GroupWeightingConstants.hpp"

namespace astdyn::orbit_determination {

namespace {

using group_weighting::ObservationKeys;

std::map<std::string, int> counts_of(const std::vector<ObservationKeys>& keys) {
    std::map<std::string, int> counts;
    for (const auto& key : keys) ++counts[key.year_group];
    return counts;
}

/// A TESS sector is always a group of its own: its errors are shared.
bool is_own_group(const ObservationKeys& key,
                  const std::map<std::string, int>& counts) {
    return key.station_group == group_weighting::TESS_STATION ||
           counts.at(key.year_group) >= group_weighting::MIN_GROUP_OBSERVATIONS;
}

}  // namespace

int assign_jackknife_groups(
    std::vector<observations::OpticalObservation>& obs) {
    const auto keys = group_weighting::keys_of_all(obs);
    const auto counts = counts_of(keys);
    std::map<std::string, int> ids;
    for (size_t i = 0; i < obs.size(); ++i) {
        const std::string& group =
            is_own_group(keys[i], counts) ? keys[i].year_group
                                          : keys[i].station_group;
        obs[i].jackknife_group =
            ids.emplace(group, static_cast<int>(ids.size())).first->second;
    }
    return static_cast<int>(ids.size());
}

bool is_jackknife_covariance_named(const std::string& name) {
    if (name == "formal") return false;
    if (name == "jackknife") return true;
    throw std::invalid_argument("diffcorr.covariance: '" + name +
                                "' sconosciuta (formal, jackknife, cr2)");
}

bool is_cluster_covariance_named(const std::string& name) {
    return name == "cr2";
}

bool is_carpino_rejection_named(const std::string& name) {
    if (name == "ramp") return false;
    if (name == "carpino") return true;
    throw std::invalid_argument("diffcorr.outlier_rejection: '" + name +
                                "' sconosciuta (ramp, carpino)");
}

}  // namespace astdyn::orbit_determination
