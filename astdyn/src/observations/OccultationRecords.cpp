/**
 * @file OccultationRecords.cpp
 * @brief Names of the occultation sigmas and the catalogue's own records of
 *        occultations.
 */
#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "Occult4AstrometryConstants.hpp"
#include "astdyn/observations/Occult4Astrometry.hpp"

namespace astdyn::observations {
namespace {

using occult4::SAME_EVENT_DAYS;

bool is_occultation(const OpticalObservation& obs) {
    return obs.observatory_code == OCCULTATION_STATION ||
           obs.observatory_code == TOPOCENTRIC_OCCULTATION_STATION;
}

}  // namespace

OccultationSigmas occultation_sigmas_named(const std::string& name) {
    if (name == "radec") return OccultationSigmas::RADEC;
    if (name == "path") return OccultationSigmas::PATH;
    throw std::invalid_argument("diffcorr.occultations_sigmas: '" + name +
                                "' sconosciuta (radec, path)");
}

std::size_t drop_catalog_occultations(
    const std::vector<OpticalObservation>& occultations,
    std::vector<OpticalObservation>& all) {
    return std::erase_if(all, [&occultations](const auto& obs) {
        return is_occultation(obs) &&
               std::ranges::any_of(occultations, [&obs](const auto& event) {
                   return std::abs(event.time.mjd() - obs.time.mjd()) <
                          SAME_EVENT_DAYS;
               });
    });
}

}  // namespace astdyn::observations
