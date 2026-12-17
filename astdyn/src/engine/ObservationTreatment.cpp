/**
 * @file ObservationTreatment.cpp
 * @brief Sigmas and debiasing of the observations before the fit.
 */
#include "ObservationTreatment.hpp"

#include <iostream>
#include <utility>

#include "astdyn/observations/AstDysNightSigmas.hpp"
#include "astdyn/observations/CatalogDebiasing.hpp"
#include "astdyn/observations/TessSectorBias.hpp"
#include "astdyn/observations/VeresWeights.hpp"

namespace astdyn::observation_treatment {

using observations::OpticalObservation;

bool uses_station_sigmas(const AstDynConfig& config) {
    return config.fit_batch_deweighting &&
           config.fit_night_weighting !=
               observations::NightWeightingModel::VERES_ON_INPUT;
}

/// The observations with the station sigmas a night model starts from:
/// AstDyS's night factor is taken out of the .rwo ones, counting the nights
/// of the whole .rwo as AstDyS did.
std::vector<OpticalObservation> with_station_sigmas(
    std::vector<OpticalObservation> observations, const AstDynConfig& config) {
    if (!uses_station_sigmas(config)) return observations;
    if (config.fit_veres2017_sigmas) {
        const int changed = observations::apply_veres2017_sigmas(observations);
        if (config.verbose)
            std::cout << "Sigma di Veres 2017 (JPL) su " << changed
                      << " osservazioni\n";
        return observations;
    }
    const int divided =
        observations::remove_astdys_night_factor(observations);
    if (config.verbose)
        std::cout << "Sigma per stazione dal .rwo: " << divided
                  << " osservazioni senza il fattore per notte di AstDyS\n";
    return observations;
}

/// The observations debiased as JPL does, when its table is configured.
std::vector<OpticalObservation> with_jpl_debiasing(
    std::vector<OpticalObservation> observations, const AstDynConfig& config) {
    if (config.fit_catalog_debiasing_file.empty()) return observations;
    const int debiased =
        observations::JplCatalogDebiasing::cached(
            config.fit_catalog_debiasing_file)
            .debias(observations);
    if (config.verbose)
        std::cout << "Debiasing JPL (Eggl 2020) su " << debiased
                  << " osservazioni\n";
    return observations;
}

/// The observations without the bias of their TESS sector, when a table
/// of them is configured.
std::vector<OpticalObservation> without_tess_sector_bias(
    std::vector<OpticalObservation> observations, const AstDynConfig& config) {
    if (config.fit_tess_sector_bias_file.empty()) return observations;
    const int corrected =
        observations::TessSectorBiasTable::read(
            config.fit_tess_sector_bias_file)
            .remove_from(observations);
    if (config.verbose)
        std::cout << "Bias dei settori TESS tolto da " << corrected
                  << " osservazioni\n";
    return observations;
}

std::vector<OpticalObservation> treated(
    std::vector<OpticalObservation> observations, const AstDynConfig& config) {
    return without_tess_sector_bias(
        with_jpl_debiasing(with_station_sigmas(std::move(observations), config),
                           config),
        config);
}

}  // namespace astdyn::observation_treatment
