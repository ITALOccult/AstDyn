/**
 * @file ObservationTreatment.cpp
 * @brief Sigmas and debiasing of the observations before the fit.
 */
#include "ObservationTreatment.hpp"

#include <filesystem>
#include <iostream>
#include <utility>

#include "astdyn/io/PathUtils.hpp"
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

/// Says that the debiasing table is missing: built once per process.
struct MissingTableNotice {
    explicit MissingTableNotice(const std::string& path) {
        std::cerr << "[fit] debiasing Eggl 2020: tabella " << path
                  << " assente, resta FCCT14 (installarla con "
                     "ioccultcalc_setup.py --debias)\n";
    }
};

/// bias.dat of the eggl2020 debiasing, empty when it is not there: the fit
/// then keeps FCCT14, and says so once.
std::string eggl2020_table(const AstDynConfig& config) {
    const std::string path = io::expand_home(config.fit_catalog_debiasing_file);
    if (std::filesystem::exists(path)) return path;
    static const MissingTableNotice notice(path);
    return {};
}

/// The FCCT14 bias the .rwo subtracted, added back (debiasing "none").
int without_catalog_debiasing(std::vector<OpticalObservation>& observations) {
    int restored = 0;
    for (auto& obs : observations) {
        if (obs.catalog_bias_ra_arcsec == 0.0 &&
            obs.catalog_bias_dec_arcsec == 0.0)
            continue;
        observations::restore_catalog_bias(obs);
        ++restored;
    }
    return restored;
}

/// The observations with the catalogue debiasing of the configuration.
std::vector<OpticalObservation> with_catalog_debiasing(
    std::vector<OpticalObservation> observations, const AstDynConfig& config) {
    if (config.fit_catalog_debiasing == CatalogDebiasing::NONE) {
        const int restored = without_catalog_debiasing(observations);
        if (config.verbose)
            std::cout << "Debiasing FCCT14 tolto da " << restored
                      << " osservazioni\n";
        return observations;
    }
    if (config.fit_catalog_debiasing != CatalogDebiasing::EGGL2020)
        return observations;
    const std::string table = eggl2020_table(config);
    if (table.empty()) return observations;
    const int debiased =
        observations::JplCatalogDebiasing::cached(table).debias(observations);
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
    auto with_sigmas = with_station_sigmas(std::move(observations), config);
    return without_tess_sector_bias(
        with_catalog_debiasing(std::move(with_sigmas), config), config);
}

}  // namespace astdyn::observation_treatment
