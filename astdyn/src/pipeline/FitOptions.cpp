/**
 * @file FitOptions.cpp
 * @brief Every choice of the orbit fit, as one struct of the pipeline API.
 */
#include "astdyn/pipeline/FitOptions.hpp"

#include "astdyn/FitProfile.hpp"

namespace astdyn::pipeline {
namespace {

void copy_weights_and_sources(const FitOptions& o, AstDynConfig& c) {
    c.fit_profile = o.profile;
    c.fit_gaia_fpr = o.gaia_fpr.source;
    c.fit_gaia_fpr_cache_dir = o.gaia_fpr.cache_dir;
    c.fit_gaia_light_deflection = o.gaia_fpr.has_light_deflection;
    c.fit_gaia_photocentre = o.gaia_fpr.has_photocentre;
    c.fit_night_weighting = o.weights.night_weighting;
    c.fit_station_floor = o.weights.has_station_floor;
    c.fit_group_weighting = o.weights.group_weighting;
    c.fit_station_weight_min = o.weights.station_weight_min;
    c.fit_catalog_debiasing = o.debiasing.catalog;
    c.fit_catalog_debiasing_file = o.debiasing.eggl2020_table;
}

void copy_covariance_and_rejection(const FitOptions& o, AstDynConfig& c) {
    c.fit_jackknife_covariance = o.covariance.is_jackknife;
    c.fit_jackknife_min_groups = o.covariance.jackknife_min_groups;
    c.fit_cluster_covariance = o.covariance.is_cluster;
    c.fit_carpino_rejection = o.rejection.is_carpino;
    c.fit_carpino_keeps_gaia_fpr = o.rejection.keeps_gaia_fpr;
    c.fit_rkf78 = o.is_rkf78;
}

}  // namespace

AstDynConfig with_fit_integrator(AstDynConfig config) {
    if (config.fit_rkf78 && config.integrator_type == IntegratorType::RK4)
        config.integrator_type = IntegratorType::RKF78;
    return config;
}

FitOptions FitOptions::of(FitProfile profile) {
    AstDynConfig config;
    apply_fit_profile(profile, config);
    return fit_options_of(config);
}

FitOptions fit_options_of(const AstDynConfig& c) {
    FitOptions o;
    o.profile = c.fit_profile;
    o.gaia_fpr = {c.fit_gaia_fpr, c.fit_gaia_fpr_cache_dir,
                  c.fit_gaia_light_deflection, c.fit_gaia_photocentre};
    o.weights = {c.fit_night_weighting, c.fit_station_floor,
                 c.fit_group_weighting, c.fit_station_weight_min};
    o.debiasing = {c.fit_catalog_debiasing, c.fit_catalog_debiasing_file};
    o.covariance = {c.fit_jackknife_covariance, c.fit_jackknife_min_groups,
                    c.fit_cluster_covariance};
    o.rejection = {c.fit_carpino_rejection, c.fit_carpino_keeps_gaia_fpr};
    o.is_rkf78 = c.fit_rkf78;
    return o;
}

void apply_fit_options(const FitOptions& options, AstDynConfig& config) {
    copy_weights_and_sources(options, config);
    copy_covariance_and_rejection(options, config);
}

}  // namespace astdyn::pipeline
