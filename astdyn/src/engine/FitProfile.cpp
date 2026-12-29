/**
 * @file FitProfile.cpp
 * @brief The two presets of the orbit fit and the names of its choices.
 */
#include "astdyn/FitProfile.hpp"

#include <stdexcept>

namespace astdyn {
namespace {

using observations::NightWeightingModel;
using orbit_determination::GroupWeightingMode;

/// What the fit of release 4.2.1 did: no Gaia unless beside the .rwo, Veres
/// night factor on the .rwo sigmas, station weights down to 0.5, FCCT14,
/// formal covariance, ramp rejection.
void apply_legacy(AstDynConfig& c) {
    c.fit_gaia_fpr = GaiaFprSource::COMPANION;
    c.fit_night_weighting = NightWeightingModel::VERES_ON_INPUT;
    c.fit_station_floor = true;
    c.fit_group_weighting = GroupWeightingMode::OFF;
    c.fit_jackknife_covariance = false;
    c.fit_cluster_covariance = false;
    c.fit_carpino_rejection = false;
    c.fit_carpino_keeps_gaia_fpr = false;
    c.fit_catalog_debiasing = CatalogDebiasing::FCCT14;
    c.fit_station_weight_min = orbit_determination::STATION_FACTOR_MIN_LEGACY;
    c.fit_rkf78 = false;
    c.fit_gaia_light_deflection = false;
    c.fit_gaia_photocentre = false;
}

void apply_italoccult(AstDynConfig& c) {
    const AstDynConfig defaults;
    c.fit_gaia_fpr = defaults.fit_gaia_fpr;
    c.fit_night_weighting = defaults.fit_night_weighting;
    c.fit_station_floor = defaults.fit_station_floor;
    c.fit_group_weighting = defaults.fit_group_weighting;
    c.fit_jackknife_covariance = defaults.fit_jackknife_covariance;
    c.fit_cluster_covariance = defaults.fit_cluster_covariance;
    c.fit_carpino_rejection = defaults.fit_carpino_rejection;
    c.fit_carpino_keeps_gaia_fpr = defaults.fit_carpino_keeps_gaia_fpr;
    c.fit_catalog_debiasing = defaults.fit_catalog_debiasing;
    c.fit_station_weight_min = defaults.fit_station_weight_min;
    c.fit_rkf78 = defaults.fit_rkf78;
    c.fit_gaia_light_deflection = defaults.fit_gaia_light_deflection;
    c.fit_gaia_photocentre = defaults.fit_gaia_photocentre;
}

}  // namespace

void apply_fit_profile(FitProfile profile, AstDynConfig& config) {
    config.fit_profile = profile;
    if (profile == FitProfile::LEGACY)
        apply_legacy(config);
    else
        apply_italoccult(config);
}

FitProfile fit_profile_named(const std::string& name) {
    if (name == "italoccult") return FitProfile::ITALOCCULT;
    if (name == "legacy") return FitProfile::LEGACY;
    throw std::invalid_argument("fit.profile: '" + name +
                                "' sconosciuto (italoccult, legacy)");
}

std::string name_of(FitProfile profile) {
    return profile == FitProfile::LEGACY ? "legacy" : "italoccult";
}

GaiaFprSource gaia_fpr_source_named(const std::string& name) {
    if (name == "off") return GaiaFprSource::OFF;
    if (name == "companion") return GaiaFprSource::COMPANION;
    if (name == "archive" || name == "on") return GaiaFprSource::ARCHIVE;
    throw std::invalid_argument("diffcorr.gaia_fpr: '" + name +
                                "' sconosciuta (off, companion, archive)");
}

void select_catalog_debiasing(const std::string& value, AstDynConfig& config) {
    if (value == "fcct14" || value.empty()) {
        config.fit_catalog_debiasing = CatalogDebiasing::FCCT14;
    } else if (value == "none") {
        config.fit_catalog_debiasing = CatalogDebiasing::NONE;
    } else if (value == "eggl2020") {
        config.fit_catalog_debiasing = CatalogDebiasing::EGGL2020;
    } else {
        config.fit_catalog_debiasing = CatalogDebiasing::EGGL2020;
        config.fit_catalog_debiasing_file = value;
    }
}

}  // namespace astdyn
