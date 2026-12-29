/**
 * @file AstDynEngineConfig.cpp
 * @brief AstDynEngine: settings from a YAML or JSON configuration file.
 */
#include "astdyn/star/StarOptions.hpp"
#include "astdyn/AstDynEngine.hpp"

#include "astdyn/AstDynEngineDefaults.hpp"
#include "astdyn/FitProfile.hpp"
#include "astdyn/observations/VeresWeights.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <iostream>
#include <stdexcept>

namespace astdyn {

namespace defaults = engine_defaults;

namespace {

/// Source and cache of the Gaia FPR astrometry (diffcorr.gaia_fpr*).
void load_gaia_fpr_options(const core::IOCConfig& ioc, AstDynConfig& c) {
    if (ioc.has("diffcorr.gaia_fpr"))
        c.fit_gaia_fpr = gaia_fpr_source_named(
            ioc.get<std::string>("diffcorr.gaia_fpr", ""));
    c.fit_gaia_fpr_cache_dir = ioc.get<std::string>(
        "diffcorr.gaia_fpr_cache", c.fit_gaia_fpr_cache_dir);
    c.fit_gaia_light_deflection = ioc.get<bool>(
        "diffcorr.gaia_light_deflection", c.fit_gaia_light_deflection);
    c.fit_gaia_photocentre =
        ioc.get<bool>("diffcorr.gaia_photocentre", c.fit_gaia_photocentre);
    c.fit_gaia_fpr_required = ioc.get<bool>("diffcorr.gaia_fpr_required",
                                            c.fit_gaia_fpr_required);
}

/// Occultations of Occult4 in the fit (diffcorr.occultations*).
void load_occultation_fit_options(const core::IOCConfig& ioc,
                                  AstDynConfig& c) {
    c.fit_occultations_file = ioc.get<std::string>(
        "diffcorr.occultations", c.fit_occultations_file);
    c.fit_occultations_before_mjd = ioc.get<double>(
        "diffcorr.occultations_before_mjd", c.fit_occultations_before_mjd);
    if (ioc.has("diffcorr.occultations_sigmas"))
        c.fit_occultations_sigmas = observations::occultation_sigmas_named(
            ioc.get<std::string>("diffcorr.occultations_sigmas", ""));
    c.fit_occultations_replace_catalog =
        ioc.get<bool>("diffcorr.occultations_replace_catalog",
                      c.fit_occultations_replace_catalog);
}

void select_covariance(const std::string& name, AstDynConfig& c) {
    c.fit_cluster_covariance =
        orbit_determination::is_cluster_covariance_named(name);
    c.fit_jackknife_covariance =
        !c.fit_cluster_covariance &&
        orbit_determination::is_jackknife_covariance_named(name);
}

/// Covariance and rejection of the fit (diffcorr.*).
void load_covariance_and_rejection(const core::IOCConfig& ioc,
                                   AstDynConfig& c) {
    if (ioc.has("diffcorr.outlier_rejection"))
        c.fit_carpino_rejection =
            orbit_determination::is_carpino_rejection_named(
                ioc.get<std::string>("diffcorr.outlier_rejection", ""));
    c.fit_carpino_keeps_gaia_fpr = ioc.get<bool>(
        "diffcorr.carpino_keeps_gaia", c.fit_carpino_keeps_gaia_fpr);
    if (ioc.has("diffcorr.covariance"))
        select_covariance(ioc.get<std::string>("diffcorr.covariance", ""), c);
    c.fit_jackknife_min_groups = ioc.get<int>("diffcorr.jackknife_min_groups",
                                              c.fit_jackknife_min_groups);
    if (ioc.has("diffcorr.nongrav_fit"))
        c.fit_nongrav_parameters =
            orbit_determination::differential_correction::
                nongrav_parameters_named(
            ioc.get<std::string>("diffcorr.nongrav_fit", ""));
}

/// Sigmas, debiasing, rejection and covariance of the fit (diffcorr.*).
void load_observation_treatment_options(const core::IOCConfig& ioc,
                                        AstDynConfig& c) {
    if (ioc.has("diffcorr.station_sigmas"))
        c.fit_veres2017_sigmas = observations::is_veres2017_sigmas_named(
            ioc.get<std::string>("diffcorr.station_sigmas", ""));
    if (ioc.has("diffcorr.catalog_debiasing"))
        select_catalog_debiasing(
            ioc.get<std::string>("diffcorr.catalog_debiasing", ""), c);
    c.fit_tess_sector_bias_file = ioc.get<std::string>(
        "diffcorr.tess_sector_bias", c.fit_tess_sector_bias_file);
    c.fit_station_floor =
        ioc.get<bool>("diffcorr.station_floor", c.fit_station_floor);
    c.fit_station_weight_min = ioc.get<double>("diffcorr.station_weight_min",
                                               c.fit_station_weight_min);
    c.fit_rkf78 = ioc.get<bool>("diffcorr.fit_rkf78", c.fit_rkf78);
    c.fit_gaia_fpr_size_factor = ioc.get<double>(
        "diffcorr.gaia_fpr_size_factor", c.fit_gaia_fpr_size_factor);
    load_gaia_fpr_options(ioc, c);
    load_covariance_and_rejection(ioc, c);
    load_occultation_fit_options(ioc, c);
}

}  // namespace

void read_fit_choices(const core::IOCConfig& ioc, AstDynConfig& c) {
    // The preset first: the single keys below override what they name.
    if (ioc.has("fit.profile"))
        apply_fit_profile(
            fit_profile_named(ioc.get<std::string>("fit.profile", "")), c);
    if (ioc.has("diffcorr.night_weighting"))
        c.fit_night_weighting = observations::night_weighting_model_named(
            ioc.get<std::string>("diffcorr.night_weighting", ""));
    if (ioc.has("diffcorr.group_weighting"))
        c.fit_group_weighting = orbit_determination::group_weighting_mode_named(
            ioc.get<std::string>("diffcorr.group_weighting", ""));
    load_observation_treatment_options(ioc, c);
}

namespace {

/// Method, step and tolerance (integrator.*).
void load_integrator_settings(const core::IOCConfig& ioc,
                              AstDynConfig& config) {
    config.integrator_type =
        string_to_integrator(ioc.get<std::string>("integrator.type", "RK4"));
    config.initial_step_size =
        ioc.get<double>("integrator.step_size", defaults::STEP_SIZE_DAYS);
    config.tolerance =
        ioc.get<double>("integrator.tolerance", defaults::TOLERANCE);
    config.aas_precision =
        ioc.get<double>("integrator.aas_precision", defaults::AAS_PRECISION);
    config.aas_time_symmetric =
        ioc.get<bool>("integrator.aas_time_symmetric", false);
}

/// Forces and ephemeris files (physics.*, ephemeris.*).
void load_physics_settings(const core::IOCConfig& ioc, AstDynConfig& config) {
    config.propagator_settings =
        propagation::PropagatorSettings::from_config(ioc);
    // Legacy key of the default asteroid set (separate from use_30_set).
    config.propagator_settings.use_default_asteroid_set =
        ioc.get<bool>("physics.asteroids.use_default_17",
                      config.propagator_settings.use_default_asteroid_set);
    config.ephemeris_type =
        string_to_ephemeris(ioc.get<std::string>("ephemeris.type", "DE441"));
    config.ephemeris_file =
        ioc.get<std::string>("ephemeris.file", config.ephemeris_file);
    config.asteroid_ephemeris_file =
        ioc.get<std::string>("ephemeris.asteroid_file", "");
}

/// State transition matrix (stm.*).
void load_stm_options(const core::IOCConfig& ioc, AstDynConfig& config) {
    if (ioc.has("stm.jacobian"))
        orbit_determination::select_stm_jacobian(
            config.stm, ioc.get<std::string>("stm.jacobian", ""));
    if (ioc.has("stm.integrator"))
        orbit_determination::select_stm_integrator(
            config.stm, ioc.get<std::string>("stm.integrator", ""));
    if (ioc.has("stm.transport"))
        orbit_determination::select_stm_transport(
            config.stm, ioc.get<std::string>("stm.transport", ""));
}

/// Weights of the observations (diffcorr.*).
void load_observation_weight_options(const core::IOCConfig& ioc,
                                     AstDynConfig& c) {
    c.fit_use_reported_uncertainties =
        ioc.get<bool>("diffcorr.reported_uncertainties",
                      c.fit_use_reported_uncertainties);
    c.fit_station_weight_table = ioc.get<std::string>(
        "diffcorr.station_weight_table", c.fit_station_weight_table);
    c.fit_station_weight_table_factor =
        ioc.get<double>("diffcorr.station_weight_table_factor",
                        c.fit_station_weight_table_factor);
    read_fit_choices(ioc, c);
}

/// Arc, tolerance and weights of the fit (diffcorr.*).
void load_fit_options(const core::IOCConfig& ioc, AstDynConfig& c) {
    c.fit_enabled = ioc.get<bool>("diffcorr.enabled", c.fit_enabled);
    // Arc of the fit: canonical key diffcorr.window_days (days, as written by
    // the IOccultCalc app); diffcorr.obs_years (years) is still read, and
    // window_days wins when both are present.
    c.fit_obs_years = ioc.get<double>("diffcorr.obs_years", c.fit_obs_years);
    if (ioc.has("diffcorr.window_days")) {
        c.fit_obs_years = ioc.get<double>("diffcorr.window_days", 0.0) /
                          constants::DAYS_PER_YEAR;
    }
    c.fit_tolerance = ioc.get<double>("diffcorr.tolerance", c.fit_tolerance);
    c.fit_batch_deweighting =
        ioc.get<bool>("diffcorr.batch_deweighting", c.fit_batch_deweighting);
    c.fit_station_weights =
        ioc.get<bool>("diffcorr.station_weights", c.fit_station_weights);
    c.fit_use_rwo_selection =
        ioc.get<bool>("diffcorr.use_rwo_selection", c.fit_use_rwo_selection);
    load_observation_weight_options(ioc, c);
    load_stm_options(ioc, c);
}

/// Iterations, rejection and corrections of the fit (diffcorr.*).
void load_fitting_settings(const core::IOCConfig& ioc, AstDynConfig& c) {
    c.max_iterations = ioc.get<int>("diffcorr.max_iter", c.max_iterations);
    c.convergence_threshold =
        ioc.get<double>("diffcorr.convergence", c.convergence_threshold);
    c.outlier_sigma =
        ioc.get<double>("diffcorr.outlier_sigma", c.outlier_sigma);
    c.outlier_max_sigma =
        ioc.get<double>("diffcorr.outlier_max_sigma", c.outlier_max_sigma);
    c.outlier_min_sigma =
        ioc.get<double>("diffcorr.outlier_min_sigma", c.outlier_min_sigma);
    c.light_time_correction =
        ioc.get<bool>("diffcorr.light_time", c.light_time_correction);
    c.aberrazione_differenziale =
        ioc.get<bool>("diffcorr.aberration", c.aberrazione_differenziale);
    c.deflessione_relativistica =
        ioc.get<bool>("diffcorr.light_deflection", c.deflessione_relativistica);
    load_fit_options(ioc, c);
}

/// Limits on events, site and star (occultation.*).
void load_occultation_limits(const core::IOCConfig& ioc, AstDynConfig& config) {
    auto& occ = config.occultation_settings;
    occ.min_duration_s = ioc.get<double>("occultation.min_duration", 0.0);
    occ.min_asteroid_diameter_km =
        ioc.get<double>("occultation.min_diameter", 0.0);
    occ.max_obs_dist_km = ioc.get<double>("occultation.max_dist_km", 0.0);
    occ.obs_lat = ioc.get<double>("occultation.lat", 0.0);
    occ.obs_lon = ioc.get<double>("occultation.lon", 0.0);
    occ.max_gaia_ruwe =
        ioc.get<double>("occultation.max_ruwe", defaults::MAX_GAIA_RUWE);
    occ.max_moon_phase =
        ioc.get<double>("occultation.max_moon_phase", defaults::MAX_MOON_PHASE);
    occ.star_options = star::star_options_from(ioc);
}

/// occultation.min_sun_alt: degrees, or none/off/false for no limit. An
/// unreadable value is an error: falling back to the default would discard
/// events without a word.
double sun_limit_deg(const core::IOCConfig& ioc) {
    const auto value =
        ioc.get<nlohmann::json>("occultation.min_sun_alt", nullptr);
    if (value.is_null()) return astrometry::DEFAULT_SUN_LIMIT_DEG;
    if (value.is_number()) return value.get<double>();
    if (value == "none" || value == "off" || value == false)
        return astrometry::NO_SUN_LIMIT_DEG;
    throw std::invalid_argument(
        "occultation.min_sun_alt: expected degrees or none, found " +
        value.dump());
}

/// Filters of the occultation search (occultation.*).
void load_occultation_settings(const core::IOCConfig& ioc,
                               AstDynConfig& config) {
    auto& occ = config.occultation_settings;
    occ.min_sun_altitude = sun_limit_deg(ioc);
    occ.min_object_altitude = ioc.get<double>(
        "occultation.min_obj_alt", defaults::MIN_OBJECT_ALTITUDE_DEG);
    occ.min_moon_dist = ioc.get<double>("occultation.min_moon_dist",
                                        defaults::MIN_MOON_DISTANCE_DEG);
    occ.min_mag_drop =
        ioc.get<double>("occultation.min_mag_drop", defaults::MIN_MAG_DROP);
    occ.max_mag_star = ioc.get<double>("occultation.max_mag_star",
                                       defaults::MAX_STAR_MAGNITUDE);
    occ.filter_daylight = ioc.get<bool>("occultation.filter_daylight", true);
    occ.use_proper_motion =
        ioc.get<bool>("occultation.use_proper_motion", true);
    occ.use_parallax = ioc.get<bool>("occultation.use_parallax", true);
    occ.max_shadow_distance = physics::Distance::from_km(ioc.get<double>(
        "occultation.max_shadow_dist", defaults::MAX_SHADOW_DISTANCE_KM));
    load_occultation_limits(ioc, config);
}

/// File of the Earth orientation parameters.
void load_earth_orientation(const core::IOCConfig& ioc, AstDynConfig& config) {
    config.eop_file = ioc.get<std::string>("earth_orientation.file", "");
    if (!config.eop_file.empty()) time::require_eop_file(config.eop_file);
}

}  // namespace

void EngineOrbit::load_config(const std::string& config_file) {
    if (config_.verbose)
        std::cout << "Loading configuration from: " << config_file << "\n";
    core::IOCConfig ioc;
    if (!ioc.load(config_file)) return;
    load_integrator_settings(ioc, config_);
    load_physics_settings(ioc, config_);
    load_fitting_settings(ioc, config_);
    load_occultation_settings(ioc, config_);
    load_earth_orientation(ioc, config_);
    config_.verbose = ioc.get<bool>("verbose", true);
    update_propagator();
}

}  // namespace astdyn
