/**
 * @file AstDynEngine.hpp
 * @brief Main OrbFit engine for orbit determination
 * @author ITALOccult AstDyn Team
 * @date 2025-11-24
 */

#ifndef ASTDYN_ORBFITENGINE_HPP
#define ASTDYN_ORBFITENGINE_HPP

#include "astdyn/observations/NightlyDeweighting.hpp"
#include "astdyn/orbit_determination/StationWeights.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"
#include "astdyn/core/physics_state.hpp"
#include <chrono>
#include "astdyn/propagation/Propagator.hpp"
#include "astdyn/observations/ObservationManager.hpp"
#include "astdyn/orbit_determination/OrbitFitter.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/propagation/OrbitalElements.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/core/Enums.hpp"
#include "astdyn/close_approach/CloseApproach.hpp"
#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/core/IOCConfig.hpp"
#include <memory>
#include <vector>
#include <set>
#include <string>
#include <iostream>
#include <cstdlib>
#include <filesystem>
#include <system_error>

namespace astdyn {

/// Returns the default path for the planetary ephemeris file.
/// Priority: ASTDYN_EPHEMERIS_PATH env var →
/// ~/.ioccultcalc/ephemerides/de441.bsp if present →
/// ~/.ioccultcalc/ephemerides/de440s.bsp (what ioccultcalc_setup.py installs) →
/// "de441.bsp"
inline std::string resolve_default_ephemeris_path() {
    if (const char* env = std::getenv("ASTDYN_EPHEMERIS_PATH")) {
        return std::string(env);
    }
    if (const char* home = std::getenv("HOME")) {
        const std::string dir =
            std::string(home) + "/.ioccultcalc/ephemerides/";
        for (const char* name : {"de441.bsp", "de440s.bsp"}) {
            std::error_code ec;
            if (std::filesystem::exists(dir + name, ec)) return dir + name;
        }
        return dir + "de441.bsp";
    }
    return "de441.bsp";
}

/**
 * @brief Configuration for OrbFit engine
 */
struct AstDynConfig {
    // Propagation settings
    propagation::PropagatorSettings propagator_settings;

    // Integrator settings
    IntegratorType integrator_type =
        IntegratorType::RK4;         ///< RK4, RKF78, AAS, etc.
    double initial_step_size = 0.1;  ///< Initial step size [days]
    /// Integration tolerance. 1e-14 since 2026-12-05: RKF78 on (9091) against
    /// Horizons after 3000 days, 41 km at 1e-12, 5.8 km at 1e-13, 0.067 km at
    /// 1e-14 (0.2 s).
    double tolerance = 1e-14;
    /// AAS time-symmetric step: no secular energy drift (symplectic-like), ~4x
    /// the cost.
    bool aas_time_symmetric = false;
    double aas_precision = 1e-2;  ///< AAS step precision (order 6 since
                                  ///< 2026-12-05; was 1e-4 with order 4)

    // Ephemeris Configuration
    EphemerisType ephemeris_type =
        EphemerisType::DE441;  ///< Analytical, DE441 (Default to high
                               ///< precision)
    std::string ephemeris_file = resolve_default_ephemeris_path();
    std::string asteroid_ephemeris_file = "";

    // Differential correction settings
    int max_iterations = 10;              ///< Maximum DC iterations
    double convergence_threshold = 1e-6;  ///< Convergence threshold
    double outlier_sigma =
        3.0;  ///< Outlier rejection threshold (legacy/default)
    double outlier_max_sigma = 10.0;  ///< Carpentry start sigma
    double outlier_min_sigma = 3.0;   ///< Carpentry end sigma

    // Fit orbitale on-demand (Fase 5)
    bool fit_enabled = false;  ///< Attiva il fit come parametro di calcolo
    double fit_obs_years =
        0.0;  ///< Usa solo le osservazioni degli ultimi N anni (0 = tutte)
    double fit_tolerance = 0.0;  ///< Tolleranza dell'integratore durante il fit
                                 ///< (0 = usa quella corrente)
    bool fit_batch_deweighting = true;  ///< sigma * sqrt(N/4) per N > 4
                                        ///< osservazioni per notte (Veres 2017)
    bool fit_station_weights =
        true;  ///< secondo passaggio con pesi per stazione dai residui
    /// Come AstDyS: usa solo le osservazioni selezionate nel .rwo (colonna A) e
    /// nessun rigetto proprio degli outlier. Va insieme a fit_batch_deweighting
    /// e fit_station_weights spenti per avere i pesi a priori del .rwo.
    bool fit_use_rwo_selection = false;

    // Close approach settings
    close_approach::CloseApproachSettings ca_settings;

    // Occultation Settings
    astrometry::OccultationConfig occultation_settings;

    // Residual calculation settings
    bool aberrazione_differenziale = true;  ///< Apply annual aberration
    bool light_time_correction = true;      ///< Apply light-time correction
    bool deflessione_relativistica = true;  ///< Apply light deflection (GR)

    // Output settings
    bool verbose = true;            ///< Verbose output
    bool save_residuals = true;     ///< Save residual plots
    bool compute_ephemeris = true;  ///< Compute ephemeris

    // Time settings
    std::string eop_file = "";  ///< Path to IERS EOP file (finals.all)

    // Catalog Settings
    std::string preferred_catalog =
        "gaia_dr3";                      ///< gaia_dr3, ucac4 (placeholder)
    std::string catalog_bias_file = "";  ///< Path to catalog bias CSV file
};

/**
 * @brief Results from orbit determination
 */
struct OrbitDeterminationResult {
    physics::KeplerianStateTyped<core::ECLIPJ2000>
        orbit;  ///< Fitted orbital elements
    /// Covariance (6x6) of the Cartesian state at the epoch of the fit,
    /// ECLIPJ2000, AU and AU/day: (A^T W A)^-1 with the a priori weights, not
    /// scaled by chi^2.
    Eigen::MatrixXd covariance;
    std::vector<double> residuals_ra;   ///< RA residuals [arcsec]
    std::vector<double> residuals_dec;  ///< Dec residuals [arcsec]
    // Tutti inizializzati: un fit che esce prima di popolarli lasciava valori
    // indeterminati, e `converged` non inizializzato risultava vero abbastanza
    // spesso da far sostituire l'orbita con il risultato di un fit mai
    // avvenuto.
    double rms_ra = 0.0;               ///< RMS of RA residuals [arcsec]
    double rms_dec = 0.0;              ///< RMS of Dec residuals [arcsec]
    double rms_total_arcsec = 0.0;     ///< Total RMS [arcsec]
    double chi_squared = 0.0;          ///< Chi-squared statistic
    int degrees_of_freedom = 0;        ///< 2 * accepted observations - 6
    double reduced_chi_squared = 0.0;  ///< chi^2 / degrees of freedom
    int num_observations = 0;          ///< Number of observations used
    int num_rejected = 0;              ///< Number of rejected outliers
    int num_iterations = 0;            ///< Number of DC iterations
    bool converged = false;            ///< Convergence flag
    std::string exit_reason;  ///< Motivo dell'uscita dal ciclo di correzione
};

/**
 * @brief Apparent position results for occultations
 */
struct ApparentPlace {
    time::EpochTDB epoch;
    astrometry::RightAscension ra;
    astrometry::Declination dec;
    physics::Distance dist;
};

/**
 * @brief Main engine class for high-level orbit operations
 */
class AstDynEngine {
public:
    AstDynEngine();
    explicit AstDynEngine(const AstDynConfig& config);

    int load_observations(const std::string& filename);
    void add_observation(const observations::OpticalObservation& obs);
    const std::vector<observations::OpticalObservation>& observations() const {
        return obs_context_.observations();
    }
    void clear_observations() { obs_context_.clear(); }

    template <typename Frame>
    void set_initial_orbit(
        const physics::KeplerianStateTyped<Frame>& elements) {
        if constexpr (std::is_same_v<Frame, core::ECLIPJ2000>) {
            set_initial_orbit_ecl(elements);
        } else {
            auto cart = propagation::keplerian_to_cartesian(elements);
            auto pos_ecl = coordinates::ReferenceFrame::transform_pos<
                Frame, core::ECLIPJ2000>(cart.position);
            auto vel_ecl =
                coordinates::ReferenceFrame::transform_vel<Frame,
                                                           core::ECLIPJ2000>(
                    cart.position, cart.velocity);
            auto cart_ecl = physics::CartesianStateTyped<core::ECLIPJ2000>(
                cart.epoch, pos_ecl, vel_ecl, cart.gm);
            set_initial_orbit_ecl(
                propagation::cartesian_to_keplerian<core::ECLIPJ2000>(
                    cart_ecl));
        }
    }

    physics::KeplerianStateTyped<core::ECLIPJ2000>
    initial_orbit_determination();
    OrbitDeterminationResult fit_orbit();
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& orbit() const {
        return current_orbit_;
    }
    bool has_orbit() const { return has_orbit_; }

    std::vector<physics::CartesianStateTyped<core::GCRF>> compute_ephemeris(
        time::EpochTDB start_time, time::EpochTDB end_time, double step_days);
    physics::KeplerianStateTyped<core::ECLIPJ2000> propagate_to(
        time::EpochTDB target_time);

    std::vector<close_approach::CloseApproach> find_close_approaches(
        time::EpochTDB start_time, time::EpochTDB end_time);
    ApparentPlace compute_asteroid_apparent_place(
        time::EpochTDB t_occult, const std::string& observatory_code);
    ApparentPlace compute_star_apparent_place(
        const catalog::Star& star, time::EpochTDB t_occult,
        const std::string& observatory_code);
    double compute_moid(ephemeris::CelestialBody planet);

    void set_config(const AstDynConfig& config) {
        config_ = config;
        update_propagator();
    }
    void load_config(const std::string& oop_file);
    const AstDynConfig& config() const { return config_; }
    void set_verbose(bool verbose) { config_.verbose = verbose; }
    std::shared_ptr<propagation::Propagator> propagator() const {
        return propagator_;
    }
    std::shared_ptr<ephemeris::PlanetaryEphemeris> getEphemeris() const {
        return ephemeris_;
    }

    double shadow_hamiltonian_drift() const;
    long total_force_evaluations() const;
    const OrbitDeterminationResult& last_result() const { return last_result_; }

    void print_orbit_summary(std::ostream& os = std::cout) const;
    void print_residuals_summary(std::ostream& os = std::cout) const;
    void export_orbit(const std::string& filename,
                      const std::string& format = "oef");

private:
    void update_propagator();
    std::unique_ptr<propagation::Integrator> create_integrator();
    void load_ephemeris_provider();
    void load_integrator_settings(const core::IOCConfig& ioc);
    void load_physics_settings(const core::IOCConfig& ioc);
    void load_fitting_settings(const core::IOCConfig& ioc);
    void load_occultation_settings(const core::IOCConfig& ioc);
    template <typename Frame>
    OrbitDeterminationResult run_fit_in_frame();

    AstDynConfig config_;
    observations::ObservationManager obs_context_;
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris_;
    std::shared_ptr<propagation::Propagator> propagator_;
    std::unique_ptr<close_approach::CloseApproachDetector> ca_detector_;
    physics::KeplerianStateTyped<core::ECLIPJ2000> current_orbit_;
    bool has_orbit_ = false;
    OrbitDeterminationResult last_result_;
    std::string loaded_ephemeris_file_ = "";
    bool ephemeris_loaded_ = false;

    void set_initial_orbit_ecl(
        const physics::KeplerianStateTyped<core::ECLIPJ2000>& elements);
};

/// Applica una tolleranza all'integratore per la durata di uno scope e la
/// ripristina all'uscita, anche in caso di eccezione: un fit interrotto non
/// deve lasciare l'integratore alterato per i calcoli successivi.
class TolleranzaTemporanea {
public:
    TolleranzaTemporanea(std::shared_ptr<propagation::Integrator> integ,
                         double nuova)
        : integ_(integ) {
        if (integ_ && nuova > 0.0 && integ_->supports_tolerance()) {
            precedente_ = integ_->tolerance();
            attiva_ = true;
            integ_->set_tolerance(nuova);
        }
    }
    ~TolleranzaTemporanea() {
        if (attiva_) integ_->set_tolerance(precedente_);
    }
    TolleranzaTemporanea(const TolleranzaTemporanea&) = delete;
    TolleranzaTemporanea& operator=(const TolleranzaTemporanea&) = delete;

private:
    std::shared_ptr<propagation::Integrator> integ_;
    double precedente_ = 0.0;
    bool attiva_ = false;
};

/// Station codes of the observations that are not in the observatory database
/// (space-based observations carry their own position and are not checked).
inline std::string unknown_observatory_codes(
    const std::vector<observations::OpticalObservation>& observations) {
    std::set<std::string> unknown;
    const auto& database = observations::ObservatoryDatabase::getInstance();
    // An observation weighted out (sigma of hundreds of arcsec, the .rwo "999")
    // is unaffected by a few arcsec of parallax and does not need its station.
    constexpr double NEGLIGIBLE_WEIGHT_SIGMA_ARCSEC = 100.0;
    for (const auto& o : observations) {
        const bool is_weighted_out =
            o.sigma_ra.to_arcsec() >= NEGLIGIBLE_WEIGHT_SIGMA_ARCSEC ||
            o.sigma_dec.to_arcsec() >= NEGLIGIBLE_WEIGHT_SIGMA_ARCSEC;
        if (!is_weighted_out && !o.space_observer_gcrf &&
            !database.getObservatory(o.observatory_code)) {
            unknown.insert(o.observatory_code);
        }
    }
    std::string list;
    for (const auto& code : unknown) list += (list.empty() ? "" : ", ") + code;
    return list;
}

/// The fit runs in the integration frame; its covariance is published in
/// ECLIPJ2000, like the elements. Until 2026-12-06 a GCRF fit returned it
/// unrotated.
template <typename Frame>
astdyn::Matrix6d covariance_in_ecliptic(const astdyn::Matrix6d& covariance,
                                        time::EpochTDB epoch) {
    if constexpr (std::is_same_v<Frame, core::ECLIPJ2000>) {
        return covariance;
    } else {
        const Eigen::Matrix3d rotation =
            coordinates::ReferenceFrame::get_rotation<Frame, core::ECLIPJ2000>(
                epoch)
                .to_eigen();
        astdyn::Matrix6d block = astdyn::Matrix6d::Zero();
        block.topLeftCorner<3, 3>() = rotation;
        block.bottomRightCorner<3, 3>() = rotation;
        return block * covariance * block.transpose();
    }
}

template <typename Frame>
OrbitDeterminationResult AstDynEngine::run_fit_in_frame() {
    using namespace orbit_determination;
    // Tolleranza dedicata al fit: le derivate parziali non richiedono la
    // precisione della propagazione finale. Con fit_tolerance = 0 resta quella
    // corrente.
    TolleranzaTemporanea guardia(
        propagator_ ? propagator_->get_integrator() : nullptr,
        config_.fit_tolerance);
    OrbitFitter<Frame> fitter(ephemeris_, propagator_);
    // Astrometric observations: no annual aberration on the computed position,
    // whatever diffcorr.aberration says -- it would shift every residual by
    // ~20".
    fitter.set_corrections(false, config_.light_time_correction);
    DifferentialCorrectorSettings dc_settings;
    dc_settings.max_iterations = config_.max_iterations;
    dc_settings.convergence_tolerance =
        physics::Distance::from_au(config_.convergence_threshold);
    dc_settings.outlier_sigma = config_.outlier_sigma;
    dc_settings.outlier_max_sigma = config_.outlier_max_sigma;
    dc_settings.outlier_min_sigma = config_.outlier_min_sigma;
    dc_settings.reject_outliers = true;
    dc_settings.verbose = config_.verbose;
    auto cart_legacy =
        propagation::keplerian_to_cartesian<core::ECLIPJ2000>(current_orbit_);
    physics::CartesianStateTyped<Frame> initial_state;
    if constexpr (std::is_same_v<Frame, core::ECLIPJ2000>) {
        initial_state = cart_legacy;
    } else {
        auto pos_f =
            coordinates::ReferenceFrame::transform_pos<core::ECLIPJ2000, Frame>(
                cart_legacy.position, cart_legacy.epoch);
        auto vel_f =
            coordinates::ReferenceFrame::transform_vel<core::ECLIPJ2000, Frame>(
                cart_legacy.position, cart_legacy.velocity, cart_legacy.epoch);
        initial_state = physics::CartesianStateTyped<Frame>(
            cart_legacy.epoch, pos_f, vel_f, cart_legacy.gm);
    }
    // Filtro temporale: con fit_obs_years > 0 si usano solo le osservazioni
    // degli ultimi N anni rispetto all'epoca dell'orbita. Arco corto significa
    // fit piu' rapido ma orbita meno vincolata: l'accuratezza dipende dalla
    // baseline.
    std::vector<observations::OpticalObservation> obs_usate;
    if (config_.fit_obs_years > 0.0) {
        const double mjd_min =
            current_orbit_.epoch.mjd() - config_.fit_obs_years * 365.25;
        for (const auto& o : obs_context_.observations())
            if (o.time.mjd() >= mjd_min) obs_usate.push_back(o);
        if (config_.verbose)
            std::cout << "Filtro " << config_.fit_obs_years
                      << " anni: " << obs_usate.size() << " osservazioni su "
                      << obs_context_.observations().size() << "\n";
    } else {
        obs_usate = obs_context_.observations();
    }
    if (config_.fit_use_rwo_selection) {
        std::erase_if(obs_usate, [](const auto& o) {
            return o.astdys_selected && !*o.astdys_selected;
        });
        dc_settings.reject_outliers = false;
    }
    if (config_.fit_batch_deweighting) {
        const int inflated = observations::deweight_nightly_batches(obs_usate);
        if (config_.verbose)
            std::cout << "Pesi per notte (Veres 2017): " << inflated
                      << " osservazioni deweighted\n";
    }
    // An unknown station code used to be reduced from the geocentre, silently:
    // on (420248) that alone tripled the residual RMS (0.37" -> 1.39").
    if (const auto unknown = unknown_observatory_codes(obs_usate);
        !unknown.empty()) {
        throw std::runtime_error(
            "Fit: codici osservatorio sconosciuti (" + unknown +
            "); caricare il catalogo MPC degli osservatori (ObsCodes.txt)");
    }
    if (obs_usate.size() < 6) {
        throw std::runtime_error(
            "Fit: osservazioni insufficienti dopo il filtro (" +
            std::to_string(obs_usate.size()) +
            "); ne servono almeno 6 per determinare "
            "i sei elementi orbitali");
    }
    auto result_dc = fitter.fit(obs_usate, initial_state, dc_settings);
    if (config_.fit_station_weights && result_dc.converged) {
        // Second pass with each observatory weighted by the spread of its own
        // residuals -- what a station table (Veres 2017) encodes, measured
        // here.
        const auto factors = station_sigma_factors(result_dc.residuals);
        const int rescaled = apply_station_factors(obs_usate, factors);
        if (config_.verbose)
            std::cout << "Pesi per stazione: " << factors.size()
                      << " osservatori, " << rescaled
                      << " osservazioni ripesate\n";
        auto second = fitter.fit(obs_usate, result_dc.final_state, dc_settings);
        if (second.converged) result_dc = std::move(second);
    }
    physics::CartesianStateTyped<core::ECLIPJ2000> final_ecl;
    if constexpr (std::is_same_v<Frame, core::ECLIPJ2000>) {
        final_ecl = result_dc.final_state;
    } else {
        auto pos_e =
            coordinates::ReferenceFrame::transform_pos<Frame, core::ECLIPJ2000>(
                result_dc.final_state.position, result_dc.final_state.epoch);
        auto vel_e =
            coordinates::ReferenceFrame::transform_vel<Frame, core::ECLIPJ2000>(
                result_dc.final_state.position, result_dc.final_state.velocity,
                result_dc.final_state.epoch);
        final_ecl = physics::CartesianStateTyped<core::ECLIPJ2000>(
            result_dc.final_state.epoch, pos_e, vel_e,
            result_dc.final_state.gm);
    }
    current_orbit_ =
        propagation::cartesian_to_keplerian<core::ECLIPJ2000>(final_ecl);
    OrbitDeterminationResult result;
    result.orbit = current_orbit_;
    result.converged = result_dc.converged;
    result.exit_reason = result_dc.rejection_reason;
    result.rms_ra = result_dc.statistics.rms_ra.to_arcsec();
    result.rms_dec = result_dc.statistics.rms_dec.to_arcsec();
    result.rms_total_arcsec = result_dc.statistics.rms_total.to_arcsec();
    result.num_observations = result_dc.statistics.num_observations;
    result.num_iterations = result_dc.iterations;
    result.covariance = covariance_in_ecliptic<Frame>(
        result_dc.covariance, result_dc.final_state.epoch);
    result.chi_squared = result_dc.statistics.chi_squared;
    result.degrees_of_freedom = result_dc.statistics.degrees_of_freedom;
    result.reduced_chi_squared = result_dc.statistics.reduced_chi_squared;
    result.num_rejected = result_dc.statistics.num_outliers;
    for (const auto& res : result_dc.residuals) {
        if (!res.outlier) {
            result.residuals_ra.push_back(res.residual_ra.to_arcsec());
            result.residuals_dec.push_back(res.residual_dec.to_arcsec());
        }
    }
    return result;
}

}  // namespace astdyn

#endif  // ASTDYN_ORBFITENGINE_HPP
