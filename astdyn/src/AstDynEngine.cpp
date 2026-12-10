/**
 * @file AstDynEngine.cpp
 * @brief Implementation of main AstDyn engine
 */

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/orbit_determination/StateTransitionMatrix.hpp"
#include "astdyn/orbit_determination/DifferentialCorrector.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"
#include "astdyn/orbit_determination/GaussIOD.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"
#include "astdyn/observations/MPCReader.hpp"
#include "astdyn/coordinates/KeplerianElements.hpp"
#include "astdyn/astrometry/Astrometry.hpp"
#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/time/TimeScale.hpp"
#include "astdyn/io/AstDynConfig.hpp"
#include "astdyn/ephemeris/DE441Provider.hpp"
#include "astdyn/propagation/GaussIntegrator.hpp"
#include "astdyn/propagation/RadauIntegrator.hpp"
#include "astdyn/propagation/saba4_integrator.hpp"
#include "astdyn/propagation/AASIntegrator.hpp"
#include "astdyn/propagation/GRKNIntegrator.hpp"
#include "astdyn/core/IOCConfig.hpp"
#include <nlohmann/json.hpp>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <algorithm>
#include <stdexcept>
#include <mutex>

namespace astdyn {

using namespace propagation;
using namespace observations;
using namespace orbit_determination;
using namespace close_approach;

namespace {

/// Le osservazioni arrivano in due dialetti: MPC 80 colonne e OrbFit .rwo.
/// RWOReader e MPCReader hanno offset di colonna incompatibili, quindi il
/// formato va riconosciuto: l'estensione da sola non basta (i file scaricati
/// dai mirror a volte non ne hanno una).
bool looks_like_rwo(const std::string& filename) {
    if (filename.size() >= 4 &&
        filename.compare(filename.size() - 4, 4, ".rwo") == 0) {
        return true;
    }
    std::ifstream file(filename);
    std::string line;
    for (int i = 0; i < 8 && std::getline(file, line); ++i) {
        if (line.rfind("version", 0) == 0 ||
            line.find("END_OF_HEADER") != std::string::npos) {
            return true;
        }
    }
    return false;
}

}  // namespace

// ============================================================================
// Construction and Initialization
// ============================================================================

AstDynEngine::AstDynEngine() : config_() {
    ephemeris_ = std::make_shared<ephemeris::PlanetaryEphemeris>();
    update_propagator();
}

AstDynEngine::AstDynEngine(const AstDynConfig& config) : config_(config) {
    ephemeris_ = std::make_shared<ephemeris::PlanetaryEphemeris>();
    update_propagator();
}

std::unique_ptr<Integrator> AstDynEngine::create_integrator() {
    switch (config_.integrator_type) {
        case IntegratorType::RKF78:
            return std::make_unique<RKF78Integrator>(config_.initial_step_size,
                                                     config_.tolerance);
        case IntegratorType::RK4:
            return std::make_unique<RK4Integrator>(config_.initial_step_size);
        // SABA4 rewritten on 2026-12-05 with a Keplerian drift and the
        // Laskar-Robutel coefficients (the old one was second order).
        case IntegratorType::SABA4:
            return std::make_unique<SABA4Integrator>(config_.initial_step_size,
                                                     config_.tolerance);
        case IntegratorType::GAUSS:
            return std::make_unique<GaussIntegrator>(config_.initial_step_size,
                                                     config_.tolerance);
        case IntegratorType::RADAU:
            return std::make_unique<RadauIntegrator>(config_.initial_step_size,
                                                     config_.tolerance);
        case IntegratorType::AAS: {
            auto aas = std::make_unique<AASIntegrator>(
                config_.aas_precision,
                std::vector<double>{
                    config_.propagator_settings.central_body_gm});
            aas->set_time_symmetric_step(config_.aas_time_symmetric);
            return aas;
        }
        case IntegratorType::GRKN64:
            return std::make_unique<GRKNIntegrator>(config_.tolerance,
                                                    config_.initial_step_size);
        default:
            return std::make_unique<RK4Integrator>(config_.initial_step_size);
    }
}

void AstDynEngine::load_ephemeris_provider() {
    if (config_.ephemeris_type != EphemerisType::DE441 ||
        config_.ephemeris_file.empty()) {
        ephemeris_->setProvider(nullptr);
        ephemeris::PlanetaryEphemeris::setGlobalProvider(nullptr);
        ephemeris_loaded_ = false;
        return;
    }

    static std::mutex mtx;
    static std::string last_path;
    static std::shared_ptr<ephemeris::EphemerisProvider> cache;
    std::lock_guard lock(mtx);

    std::shared_ptr<ephemeris::EphemerisProvider> provider;
    if (last_path != config_.ephemeris_file) {
        try {
            auto new_provider = std::make_shared<ephemeris::DE441Provider>(
                config_.ephemeris_file);
            cache = new_provider;
            last_path = config_.ephemeris_file;
            provider = new_provider;
        } catch (...) {
            ephemeris_loaded_ = false;
            return;
        }
    } else {
        provider = cache;
    }
    // setProvider and ephemeris_loaded_ write are per-instance; safe under
    // static lock.
    ephemeris_->setProvider(provider);
    ephemeris_loaded_ = true;
    // setGlobalProvider mutates global state — set outside the static lock
    // scope to avoid holding the lock longer than necessary. Callers in
    // single-threaded contexts rely on this for astrometry; in multi-threaded
    // use, pass the provider explicitly via AstDynEngine::getEphemeris().
    ephemeris::PlanetaryEphemeris::setGlobalProvider(provider);
}

void AstDynEngine::update_propagator() {
    load_ephemeris_provider();
    // The top-level field only overrides when set: callers that configure the
    // SPK directly in propagator_settings (the app bridge does) must not have
    // it silently cleared, or the propagation falls back to the analytic
    // perturber table.
    if (!config_.asteroid_ephemeris_file.empty()) {
        config_.propagator_settings.asteroid_ephemeris_file =
            config_.asteroid_ephemeris_file;
    }
    propagator_ = std::make_shared<Propagator>(create_integrator(), ephemeris_,
                                               config_.propagator_settings);
    ca_detector_ = std::make_unique<CloseApproachDetector>(
        propagator_, ephemeris_, config_.ca_settings);
}

void AstDynEngine::load_integrator_settings(const core::IOCConfig& ioc) {
    config_.integrator_type =
        string_to_integrator(ioc.get<std::string>("integrator.type", "RK4"));
    config_.initial_step_size = ioc.get<double>("integrator.step_size", 0.1);
    // Default 1e-14 dal 2026-12-05 (RKF78 su (9091) contro Horizons a 3000
    // giorni: 41 km a 1e-12, 5.8 km a 1e-13, 0.067 km a 1e-14). Prima, 1e-13.
    // Misurato su (3830), 565 giorni, contro RADAU a 1e-13: RKF78 sbaglia di 55
    // km a 1e-11, 1.5 km a 1e-12, 0.07 km a 1e-13 -- e i 55 km finivano dritti
    // sulla traccia d'ombra. La campagna completa costa il 27% in piu' (386 s
    // contro 305 s). Il vecchio timore che 1e-12 facesse collassare il passo
    // valeva prima del fix del deadlock: oggi non succede.
    config_.tolerance = ioc.get<double>("integrator.tolerance", 1e-14);
    config_.aas_precision = ioc.get<double>("integrator.aas_precision", 1e-2);
    config_.aas_time_symmetric =
        ioc.get<bool>("integrator.aas_time_symmetric", false);
}

void AstDynEngine::load_physics_settings(const core::IOCConfig& ioc) {
    // Delegate all physics/force-model flags to
    // PropagatorSettings::from_config() which covers per-planet flags,
    // Yarkovsky, J2, PPN, etc.
    config_.propagator_settings =
        propagation::PropagatorSettings::from_config(ioc);
    // Also preserve legacy key for asteroid default set (separate from
    // use_30_set)
    config_.propagator_settings.use_default_asteroid_set =
        ioc.get<bool>("physics.asteroids.use_default_17",
                      config_.propagator_settings.use_default_asteroid_set);
    config_.ephemeris_type =
        string_to_ephemeris(ioc.get<std::string>("ephemeris.type", "DE441"));
    config_.ephemeris_file =
        ioc.get<std::string>("ephemeris.file", config_.ephemeris_file);
    config_.asteroid_ephemeris_file =
        ioc.get<std::string>("ephemeris.asteroid_file", "");
}

void AstDynEngine::load_fitting_settings(const core::IOCConfig& ioc) {
    config_.max_iterations =
        ioc.get<int>("diffcorr.max_iter", config_.max_iterations);
    config_.convergence_threshold =
        ioc.get<double>("diffcorr.convergence", config_.convergence_threshold);
    config_.outlier_sigma =
        ioc.get<double>("diffcorr.outlier_sigma", config_.outlier_sigma);
    config_.outlier_max_sigma = ioc.get<double>("diffcorr.outlier_max_sigma",
                                                config_.outlier_max_sigma);
    config_.outlier_min_sigma = ioc.get<double>("diffcorr.outlier_min_sigma",
                                                config_.outlier_min_sigma);
    config_.light_time_correction =
        ioc.get<bool>("diffcorr.light_time", config_.light_time_correction);
    config_.aberrazione_differenziale =
        ioc.get<bool>("diffcorr.aberration", config_.aberrazione_differenziale);
    config_.deflessione_relativistica = ioc.get<bool>(
        "diffcorr.light_deflection", config_.deflessione_relativistica);

    // Fit orbitale on-demand (Fase 5)
    config_.fit_enabled =
        ioc.get<bool>("diffcorr.enabled", config_.fit_enabled);
    // Arc of observations of the fit. Canonical key diffcorr.window_days (days,
    // as written by the IOccultCalc app); diffcorr.obs_years (years) is still
    // read, and window_days wins when both are present.
    config_.fit_obs_years =
        ioc.get<double>("diffcorr.obs_years", config_.fit_obs_years);
    if (ioc.has("diffcorr.window_days")) {
        config_.fit_obs_years = ioc.get<double>("diffcorr.window_days", 0.0) /
                                constants::DAYS_PER_YEAR;
    }
    config_.fit_tolerance =
        ioc.get<double>("diffcorr.tolerance", config_.fit_tolerance);
    config_.fit_batch_deweighting = ioc.get<bool>(
        "diffcorr.batch_deweighting", config_.fit_batch_deweighting);
    config_.fit_station_weights =
        ioc.get<bool>("diffcorr.station_weights", config_.fit_station_weights);
    config_.fit_use_rwo_selection = ioc.get<bool>(
        "diffcorr.use_rwo_selection", config_.fit_use_rwo_selection);
}

void AstDynEngine::load_occultation_settings(const core::IOCConfig& ioc) {
    auto& occ = config_.occultation_settings;
    occ.min_sun_altitude = ioc.get<double>("occultation.min_sun_alt", -12.0);
    occ.min_object_altitude = ioc.get<double>("occultation.min_obj_alt", 10.0);
    occ.min_moon_dist = ioc.get<double>("occultation.min_moon_dist", 5.0);
    occ.min_mag_drop = ioc.get<double>("occultation.min_mag_drop", 0.05);
    occ.max_mag_star = ioc.get<double>("occultation.max_mag_star", 16.0);
    occ.filter_daylight = ioc.get<bool>("occultation.filter_daylight", true);
    occ.use_proper_motion =
        ioc.get<bool>("occultation.use_proper_motion", true);
    occ.use_parallax = ioc.get<bool>("occultation.use_parallax", true);
    occ.max_shadow_distance = physics::Distance::from_km(
        ioc.get<double>("occultation.max_shadow_dist", 10000.0));

    // New Advanced Filters
    occ.min_duration_s = ioc.get<double>("occultation.min_duration", 0.0);
    occ.min_asteroid_diameter_km =
        ioc.get<double>("occultation.min_diameter", 0.0);
    occ.max_obs_dist_km = ioc.get<double>("occultation.max_dist_km", 0.0);
    occ.obs_lat = ioc.get<double>("occultation.lat", 0.0);
    occ.obs_lon = ioc.get<double>("occultation.lon", 0.0);

    // New Scientific Quality Filters
    occ.max_gaia_ruwe = ioc.get<double>("occultation.max_ruwe", 99.0);
    occ.max_moon_phase = ioc.get<double>("occultation.max_moon_phase", 1.0);
}

void AstDynEngine::load_config(const std::string& config_file) {
    if (config_.verbose)
        std::cout << "Loading configuration from: " << config_file << "\n";
    core::IOCConfig ioc;
    if (!ioc.load(config_file)) return;
    load_integrator_settings(ioc);
    load_physics_settings(ioc);
    load_fitting_settings(ioc);
    load_occultation_settings(ioc);
    config_.verbose = ioc.get<bool>("verbose", true);
    update_propagator();
}

// ============================================================================
// Observation Management
// ============================================================================

int AstDynEngine::load_observations(const std::string& filename) {
    int count = looks_like_rwo(filename) ? obs_context_.load_rwo(filename)
                                         : obs_context_.load_mpc(filename);
    obs_context_.sort_by_time();
    return count;
}

void AstDynEngine::add_observation(const OpticalObservation& obs) {
    obs_context_.add(obs);
}

// ============================================================================
// Orbit Determination
// ============================================================================

void AstDynEngine::set_initial_orbit_ecl(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& elements) {
    current_orbit_ = elements;
    has_orbit_ = true;
}

physics::KeplerianStateTyped<core::ECLIPJ2000>
AstDynEngine::initial_orbit_determination() {
    if (obs_context_.observations().size() < 3)
        throw std::runtime_error("Insufficient observations for IOD (need 3)");
    GaussIOD iod(ephemeris_);
    auto iod_res = iod.compute(obs_context_.observations());
    if (!iod_res.success)
        throw std::runtime_error("IOD failed: " + iod_res.error_message);
    auto pos_e = coordinates::ReferenceFrame::transform_pos<core::GCRF,
                                                            core::ECLIPJ2000>(
        iod_res.state.position, iod_res.state.epoch);
    auto vel_e = coordinates::ReferenceFrame::transform_vel<core::GCRF,
                                                            core::ECLIPJ2000>(
        iod_res.state.position, iod_res.state.velocity, iod_res.state.epoch);
    current_orbit_ = propagation::cartesian_to_keplerian<core::ECLIPJ2000>(
        {iod_res.state.epoch, pos_e, vel_e, iod_res.state.gm});
    has_orbit_ = true;
    return current_orbit_;
}

OrbitDeterminationResult AstDynEngine::fit_orbit() {
    if (!has_orbit_ || obs_context_.observations().empty())
        throw std::runtime_error("No orbit or observations for fitting");
    if (config_.verbose)
        std::cout << "\n=== Differential Correction ===\nObservations: "
                  << obs_context_.observations().size() << "\n";
    last_result_ = (propagator_->settings().integrate_in_ecliptic)
                       ? run_fit_in_frame<core::ECLIPJ2000>()
                       : run_fit_in_frame<core::GCRF>();
    return last_result_;
}

std::vector<physics::CartesianStateTyped<core::GCRF>>
AstDynEngine::compute_ephemeris(time::EpochTDB start_time,
                                time::EpochTDB end_time, double step_days) {
    if (!has_orbit_) throw std::runtime_error("No orbit available");
    std::vector<time::EpochTDB> times;
    for (time::EpochTDB t = start_time; t <= end_time;
         t += time::TimeDuration::from_days(step_days))
        times.push_back(t);
    auto res_ecl = propagator_->propagate_ephemeris(
        propagation::keplerian_to_cartesian<core::ECLIPJ2000>(current_orbit_),
        times);
    std::vector<physics::CartesianStateTyped<core::GCRF>> res_gcrf;
    res_gcrf.reserve(res_ecl.size());
    for (const auto& s : res_ecl) {
        auto p_g = coordinates::ReferenceFrame::transform_pos<core::ECLIPJ2000,
                                                              core::GCRF>(
            s.position, s.epoch);
        auto v_g = coordinates::ReferenceFrame::transform_vel<core::ECLIPJ2000,
                                                              core::GCRF>(
            s.position, s.velocity, s.epoch);
        res_gcrf.push_back({s.epoch, p_g, v_g, s.gm});
    }
    return res_gcrf;
}

physics::KeplerianStateTyped<core::ECLIPJ2000> AstDynEngine::propagate_to(
    time::EpochTDB target_time) {
    if (!has_orbit_) throw std::runtime_error("No orbit available");

    auto cart0 =
        propagation::keplerian_to_cartesian<core::ECLIPJ2000>(current_orbit_);
    auto cart_f = propagator_->propagate_cartesian(cart0, target_time);
    return propagation::cartesian_to_keplerian<core::ECLIPJ2000>(cart_f);
}

// ============================================================================
// Close Approach Analysis
// ============================================================================

std::vector<CloseApproach> AstDynEngine::find_close_approaches(
    time::EpochTDB start_time, time::EpochTDB end_time) {
    if (!has_orbit_) throw std::runtime_error("No orbit available");

    return ca_detector_->detect(current_orbit_, start_time, end_time);
}

double AstDynEngine::compute_moid(ephemeris::CelestialBody planet) {
    if (!has_orbit_) return 1e9;

    // Bridge to propagation::KeplerianElements for MOID calculator
    auto els = current_orbit_;
    propagation::KeplerianElements legacy;
    legacy.semi_major_axis = els.a.to_au();
    legacy.eccentricity = els.e;
    legacy.inclination = els.i.to_rad();
    legacy.longitude_ascending_node = els.node.to_rad();
    legacy.argument_perihelion = els.omega.to_rad();
    legacy.mean_anomaly = els.M.to_rad();
    legacy.gravitational_parameter = els.gm.to_au3_d2();

    close_approach::BodyType b_type =
        static_cast<close_approach::BodyType>(planet);
    return close_approach::MOIDCalculator::compute_moid(legacy, b_type);
}

ApparentPlace AstDynEngine::compute_asteroid_apparent_place(
    time::EpochTDB t_occult, const std::string& observatory_code) {
    if (!has_orbit_)
        throw std::runtime_error("No orbit available for apparent place");
    auto obs_res =
        astrometry::AstrometryReducer::compute_topocentric_observation(
            current_orbit_, current_orbit_.epoch, t_occult, observatory_code,
            config_);
    if (!obs_res)
        return {t_occult, astrometry::RightAscension::from_rad(0.0),
                astrometry::Declination::from_rad(0.0),
                physics::Distance::from_au(1.0)};
    return {t_occult, obs_res->ra, obs_res->dec, obs_res->distance};
}

ApparentPlace AstDynEngine::compute_star_apparent_place(
    const catalog::Star& star, time::EpochTDB t, const std::string& obs_code) {
    Eigen::Vector3d obs_pos_gcrf = Eigen::Vector3d::Zero();
    if (!obs_code.empty() && obs_code != "500" && obs_code != "@ssb") {
        auto& db = observations::ObservatoryDatabase::getInstance();
        auto obs = db.getObservatory(obs_code);
        if (obs) {
            obs_pos_gcrf = obs->getPositionGCRF(time::to_utc(t)).to_eigen_si();
        }
    }

    std::optional<Eigen::Vector3d> observer_bary = std::nullopt;
    if (ephemeris_) {
        auto earth_h = ephemeris_->getState(ephemeris::CelestialBody::EARTH, t);
        auto earth_b = ephemeris_->heliocentricToBarycentric(earth_h, t);
        observer_bary = earth_b.position.to_eigen_si() + obs_pos_gcrf;
    }

    auto star_at_t = star.predict_at(t, observer_bary);
    return {t, star_at_t.ra(), star_at_t.dec(),
            physics::Distance::from_au(1000.0)};
}

// ============================================================================
// Output and Reporting
// ============================================================================

void AstDynEngine::print_orbit_summary(std::ostream& os) const {
    os << "Orbit Summary (Ecliptic J2000):\n";
    os << "  Epoch: " << current_orbit_.epoch.mjd() << " MJD TDB\n";
    os << "  a: " << current_orbit_.a.to_au() << " AU\n";
    os << "  e: " << current_orbit_.e << "\n";
    os << "  i: " << current_orbit_.i.to_deg() << " deg\n";
}

void AstDynEngine::print_residuals_summary(std::ostream& os) const {
    os << "Residuals Summary:\n";
    os << "  RMS RA: " << last_result_.rms_ra << " arcsec\n";
    os << "  RMS Dec: " << last_result_.rms_dec << " arcsec\n";
}

void AstDynEngine::export_orbit(const std::string& filename,
                                const std::string& format) {
    if (!has_orbit_) throw std::runtime_error("No orbit available to export");
    if (filename.empty())
        throw std::runtime_error("export_orbit: filename cannot be empty");

    std::ofstream out(filename);
    if (!out.is_open())
        throw std::runtime_error(
            "export_orbit: cannot open file for writing: " + filename);

    const auto& o = current_orbit_;

    if (format == "json") {
        nlohmann::json j;
        j["frame"] = "ECLIPJ2000";
        j["epoch_mjd_tdb"] = o.epoch.mjd();
        j["elements"] = {
            {"a_au", o.a.to_au()},           {"e", o.e},
            {"i_deg", o.i.to_deg()},         {"node_deg", o.node.to_deg()},
            {"omega_deg", o.omega.to_deg()}, {"M_deg", o.M.to_deg()}};
        j["gm_au3_d2"] = o.gm.to_au3_d2();
        out << j.dump(4) << "\n";
    } else {
        // Plain text (default)
        out << std::fixed << std::setprecision(10);
        out << "# AstDyn Orbit Export\n";
        out << "# Frame: ECLIPJ2000\n";
        out << "# Epoch [MJD TDB]  = " << o.epoch.mjd() << "\n";
        out << "a [AU]             = " << o.a.to_au() << "\n";
        out << "e                  = " << o.e << "\n";
        out << "i [deg]            = " << o.i.to_deg() << "\n";
        out << "node [deg]         = " << o.node.to_deg() << "\n";
        out << "omega [deg]        = " << o.omega.to_deg() << "\n";
        out << "M [deg]            = " << o.M.to_deg() << "\n";
        out << "GM [AU^3/day^2]    = " << o.gm.to_au3_d2() << "\n";
    }
}

double AstDynEngine::shadow_hamiltonian_drift() const {
    if (propagator_) {
        return propagator_->statistics().shadow_hamiltonian_drift;
    }
    return 0.0;
}

long AstDynEngine::total_force_evaluations() const {
    if (propagator_) {
        return static_cast<long>(propagator_->statistics().num_function_evals);
    }
    return 0;
}

}  // namespace astdyn
