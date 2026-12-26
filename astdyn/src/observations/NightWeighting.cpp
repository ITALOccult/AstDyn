/**
 * @file NightWeighting.cpp
 * @brief Night factors of the JPL, AstDyS and correlated models.
 */
#include "astdyn/observations/NightWeighting.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

#include "astdyn/observations/NightWeightingConstants.hpp"
#include "astdyn/observations/NightlyDeweighting.hpp"
#include "astdyn/observations/ObservingNight.hpp"

namespace astdyn::observations {

namespace {

/// Factors on sigma_ra and sigma_dec.
struct SigmaFactors {
    double ra = 1.0;
    double dec = 1.0;
};

NightClock clock_of(NightWeightingModel model) {
    return model == NightWeightingModel::ASTDYS ? NightClock::UTC_DAY
                                                : NightClock::LOCAL_NIGHT;
}

double jpl_factor(int count) {
    if (count <= OBSERVATIONS_PER_NIGHT_UNWEIGHTED) return 1.0;
    return std::sqrt(static_cast<double>(count) /
                     OBSERVATIONS_PER_NIGHT_UNWEIGHTED);
}

double correlated_factor(int count, double correlation) {
    return std::sqrt(1.0 + (count - 1) * correlation);
}

StationCorrelations correlations_of(const OpticalObservation& obs,
                                    const StationWeightTable* table) {
    const StationCorrelations fallback{night_weighting::DEFAULT_CORRELATION,
                                       night_weighting::DEFAULT_CORRELATION};
    if (table == nullptr) return fallback;
    const auto measured =
        table->correlations(obs.observatory_code, year_of(obs.time.mjd()));
    return measured.value_or(fallback);
}

SigmaFactors factors_of(const OpticalObservation& obs, int count,
                        const NightWeighting& weighting) {
    switch (weighting.model) {
        case NightWeightingModel::JPL:
            return {jpl_factor(count), jpl_factor(count)};
        case NightWeightingModel::ASTDYS: {
            const double factor = std::sqrt(static_cast<double>(count));
            return {factor, factor};
        }
        case NightWeightingModel::CORRELATED: {
            const auto rho = correlations_of(obs, weighting.correlations);
            return {correlated_factor(count, rho.ra),
                    correlated_factor(count, rho.dec)};
        }
        default:
            return {};
    }
}

bool inflate(OpticalObservation& obs, const SigmaFactors& factors) {
    if (factors.ra == 1.0 && factors.dec == 1.0) return false;
    obs.sigma_ra =
        astrometry::Angle::from_rad(obs.sigma_ra.to_rad() * factors.ra);
    obs.sigma_dec =
        astrometry::Angle::from_rad(obs.sigma_dec.to_rad() * factors.dec);
    return true;
}

bool raise_to_floor(OpticalObservation& obs,
                    const StationWeightTable* floors) {
    if (floors == nullptr) return false;
    const auto scatter =
        floors->sigmas(obs.observatory_code, year_of(obs.time.mjd()));
    if (!scatter) return false;
    if (obs.sigma_ra.to_arcsec() >= scatter->ra_arcsec &&
        obs.sigma_dec.to_arcsec() >= scatter->dec_arcsec)
        return false;
    obs.sigma_ra = astrometry::Angle::from_arcsec(
        std::max(obs.sigma_ra.to_arcsec(), scatter->ra_arcsec));
    obs.sigma_dec = astrometry::Angle::from_arcsec(
        std::max(obs.sigma_dec.to_arcsec(), scatter->dec_arcsec));
    return true;
}

/// Applies floors and night factors to @p obs, one of @p count of its
/// night; true when a sigma grew.
static bool is_reweighted(OpticalObservation& obs, int count,
                          const NightWeighting& weighting) {
    const bool is_raised = raise_to_floor(obs, weighting.floors);
    const bool is_inflated = inflate(obs, factors_of(obs, count, weighting));
    return is_raised || is_inflated;
}

}  // namespace

NightWeightingModel night_weighting_model_named(const std::string& name) {
    static const std::map<std::string, NightWeightingModel> models{
        {"veres", NightWeightingModel::VERES_ON_INPUT},
        {"jpl", NightWeightingModel::JPL},
        {"astdys", NightWeightingModel::ASTDYS},
        {"correlated", NightWeightingModel::CORRELATED}};
    const auto found = models.find(name);
    if (found == models.end())
        throw std::invalid_argument(
            "diffcorr.night_weighting: '" + name +
            "' sconosciuto (veres, jpl, astdys, correlated)");
    return found->second;
}

int raise_to_station_floors(std::vector<OpticalObservation>& observations,
                            const StationWeightTable& floors) {
    int raised = 0;
    for (auto& obs : observations)
        if (raise_to_floor(obs, &floors)) ++raised;
    return raised;
}

int apply_night_weighting(std::vector<OpticalObservation>& observations,
                          const NightWeighting& weighting) {
    if (weighting.model == NightWeightingModel::VERES_ON_INPUT)
        return deweight_nightly_batches(observations);
    const NightClock clock = clock_of(weighting.model);
    const auto per_night = observations_per_night(observations, clock);
    int inflated = 0;
    for (auto& obs : observations) {
        const auto night =
            night_of({obs.observatory_code, obs.time.mjd()}, clock);
        if (is_reweighted(obs, per_night.at(night), weighting)) ++inflated;
    }
    return inflated;
}

}  // namespace astdyn::observations
