/**
 * @file AstDynEngineFit.cpp
 * @brief AstDynEngine: differential correction of the orbit on its
 *        observations.
 */
#include "astdyn/AstDynEngine.hpp"

#include "astdyn/AstDynEngineDefaults.hpp"
#include "FrameStates.hpp"
#include "GroupRefit.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "ObservationTreatment.hpp"

#include <optional>
#include <set>
#include <stdexcept>

namespace astdyn {

using observations::OpticalObservation;

namespace {

/// Settings of one fit and of its optional second pass.
struct FitOptions {
    orbit_determination::DifferentialCorrectorSettings dc;
    bool has_station_weights;
    double station_weight_min;
    bool is_verbose;
};

bool is_weighted_out(const OpticalObservation& o) {
    return o.sigma_ra.to_arcsec() >=
               engine_defaults::NEGLIGIBLE_WEIGHT_SIGMA_ARCSEC ||
           o.sigma_dec.to_arcsec() >=
               engine_defaults::NEGLIGIBLE_WEIGHT_SIGMA_ARCSEC;
}

/// Throws when the observations cannot give the six elements.
void verify_fit_observations(const std::vector<OpticalObservation>& obs) {
    // An unknown station code used to be reduced from the geocentre,
    // silently: on (420248) that alone tripled the residual RMS.
    if (const auto unknown = unknown_observatory_codes(obs); !unknown.empty())
        throw std::runtime_error(
            "Fit: codici osservatorio sconosciuti (" + unknown +
            "); caricare il catalogo MPC degli osservatori (ObsCodes.txt)");
    if (obs.size() < STATE_SIZE)
        throw std::runtime_error(
            "Fit: osservazioni insufficienti dopo il filtro (" +
            std::to_string(obs.size()) +
            "); ne servono almeno 6 per determinare "
            "i sei elementi orbitali");
}


template <typename Frame>
physics::CartesianStateTyped<core::ECLIPJ2000> state_in_ecliptic(
    const physics::CartesianStateTyped<Frame>& s) {
    if constexpr (std::is_same_v<Frame, core::ECLIPJ2000>) {
        return s;
    } else {
        using coordinates::ReferenceFrame;
        auto pos_e = ReferenceFrame::transform_pos<Frame, core::ECLIPJ2000>(
            s.position, s.epoch);
        auto vel_e = ReferenceFrame::transform_vel<Frame, core::ECLIPJ2000>(
            s.position, s.velocity, s.epoch);
        return physics::CartesianStateTyped<core::ECLIPJ2000>(
            s.epoch, pos_e, vel_e, s.gm);
    }
}

/// Weights each observatory by the spread of its own residuals.
void reweight_stations(
    std::vector<OpticalObservation>& obs,
    const std::vector<orbit_determination::ObservationResidual>& residuals,
    const FitOptions& options) {
    const auto factors = orbit_determination::station_sigma_factors(
        residuals, options.station_weight_min);
    const int rescaled =
        orbit_determination::apply_station_factors(obs, factors);
    if (options.is_verbose)
        std::cout << "Pesi per stazione: " << factors.size() << " osservatori, "
                  << rescaled << " osservazioni ripesate\n";
}

/// Fit, then a second pass with each observatory weighted by the spread
/// of its own residuals (what a station table, Veres 2017, encodes).
template <typename Fitter, typename State>
auto fit_with_station_weights(Fitter& fitter,
                              std::vector<OpticalObservation>& obs,
                              const State& initial,
                              const FitOptions& options) {
    auto result_dc = fitter.fit(obs, initial, options.dc);
    if (!options.has_station_weights || !result_dc.converged) return result_dc;
    reweight_stations(obs, result_dc.residuals, options);
    auto second = fitter.fit(obs, result_dc.final_state, options.dc);
    if (second.converged) result_dc = std::move(second);
    return result_dc;
}

/// Statistics of a differential correction, for the fitted orbit.
template <typename Result>
OrbitDeterminationResult fit_statistics(
    const Result& r,
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& orbit) {
    OrbitDeterminationResult result;
    result.orbit = orbit;
    result.converged = r.converged;
    result.exit_reason = r.rejection_reason;
    result.rms_ra = r.statistics.rms_ra.to_arcsec();
    result.rms_dec = r.statistics.rms_dec.to_arcsec();
    result.rms_total_arcsec = r.statistics.rms_total.to_arcsec();
    result.num_observations = r.statistics.num_observations;
    result.num_iterations = r.iterations;
    result.chi_squared = r.statistics.chi_squared;
    result.degrees_of_freedom = r.statistics.degrees_of_freedom;
    result.reduced_chi_squared = r.statistics.reduced_chi_squared;
    result.num_rejected = r.statistics.num_outliers;
    return result;
}

/// Adds the residuals of the observations kept by the fit.
template <typename Result>
void add_accepted_residuals(const Result& r, OrbitDeterminationResult& out) {
    for (const auto& res : r.residuals) {
        if (res.outlier) continue;
        out.residuals_ra.push_back(res.residual_ra.to_arcsec());
        out.residuals_dec.push_back(res.residual_dec.to_arcsec());
    }
}

/// The state block of an extended covariance rotated like
/// covariance_in_ecliptic(); the rows of the A_k are frame-free.
template <typename Frame>
Eigen::MatrixXd extended_in_ecliptic(const Eigen::MatrixXd& covariance,
                                     time::EpochTDB epoch) {
    if constexpr (std::is_same_v<Frame, core::ECLIPJ2000>) {
        return covariance;
    } else {
        if (covariance.size() == 0) return covariance;
        const Eigen::Matrix3d rotation =
            coordinates::ReferenceFrame::get_rotation<Frame, core::ECLIPJ2000>(
                epoch)
                .to_eigen();
        Eigen::MatrixXd map =
            Eigen::MatrixXd::Identity(covariance.rows(), covariance.cols());
        map.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(0, 0) = rotation;
        map.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(SPACE_DIMENSIONS,
                                                      SPACE_DIMENSIONS) =
            rotation;
        return map * covariance * map.transpose();
    }
}

/// Result of a fit in Frame, with the covariance rotated to ECLIPJ2000.
template <typename Frame, typename Result>
OrbitDeterminationResult fit_summary(
    const Result& r,
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& orbit) {
    OrbitDeterminationResult result = fit_statistics(r, orbit);
    result.covariance =
        covariance_in_ecliptic<Frame>(r.covariance, r.final_state.epoch);
    result.nongrav_au_d2 = r.nongrav_au_d2;
    result.nongrav_covariance = extended_in_ecliptic<Frame>(
        r.nongrav_covariance, r.final_state.epoch);
    add_accepted_residuals(r, result);
    return result;
}

/// The weight table with the measured night correlations, for the
/// correlated model; without one every station takes the default.
std::optional<observations::StationWeightTable> night_correlations(
    const AstDynConfig& config) {
    const bool is_correlated =
        config.fit_night_weighting ==
        observations::NightWeightingModel::CORRELATED;
    if (!is_correlated || config.fit_station_weight_table.empty())
        return std::nullopt;
    return observations::StationWeightTable::read(
        config.fit_station_weight_table);
}

}  // namespace

std::string unknown_observatory_codes(
    const std::vector<OpticalObservation>& observations) {
    std::set<std::string> unknown;
    const auto& database = observations::ObservatoryDatabase::getInstance();
    for (const auto& o : observations) {
        if (!is_weighted_out(o) && !o.space_observer_gcrf &&
            !database.getObservatory(o.observatory_code))
            unknown.insert(o.observatory_code);
    }
    std::string list;
    for (const auto& code : unknown) list += (list.empty() ? "" : ", ") + code;
    return list;
}

orbit_determination::DifferentialCorrectorSettings
EngineFitInputs::fit_settings() const {
    orbit_determination::DifferentialCorrectorSettings dc;
    dc.max_iterations = config_.max_iterations;
    dc.convergence_tolerance =
        physics::Distance::from_au(config_.convergence_threshold);
    dc.outlier_sigma = config_.outlier_sigma;
    dc.outlier_max_sigma = config_.outlier_max_sigma;
    dc.outlier_min_sigma = config_.outlier_min_sigma;
    // The .rwo selection replaces our own outlier rejection, as in AstDyS.
    dc.reject_outliers = !config_.fit_use_rwo_selection;
    dc.jackknife_covariance = config_.fit_jackknife_covariance;
    dc.cluster_covariance = config_.fit_cluster_covariance;
    dc.jackknife_min_groups = config_.fit_jackknife_min_groups;
    dc.carpino_rejection = config_.fit_carpino_rejection;
    dc.carpino_keeps_gaia_fpr = config_.fit_carpino_keeps_gaia_fpr;
    set_nongrav_fit(dc);
    dc.verbose = config_.verbose;
    return dc;
}

// With fit_obs_years > 0 only the last N years before the orbit epoch are
// used: a shorter arc fits faster but constrains the orbit less.
// The A_k move the propagator of the fit itself: its perturbers stay
// loaded. Without fitted A_k nothing is set, and the fit is as before.
void EngineFitInputs::set_nongrav_fit(
    orbit_determination::DifferentialCorrectorSettings& dc) const {
    if (config_.fit_nongrav_parameters.empty() || !propagator_) return;
    const auto& settings = propagator_->settings();
    dc.nongrav_parameters = config_.fit_nongrav_parameters;
    dc.nongrav_initial_au_d2 = {settings.yarkovsky_a1, settings.yarkovsky_a2,
                                settings.yarkovsky_a3};
    if (!settings.include_yarkovsky) dc.nongrav_initial_au_d2.setZero();
    dc.apply_nongrav = [propagator = propagator_](const Eigen::Vector3d& a) {
        propagator->set_nongrav(a);
    };
}

std::vector<OpticalObservation> EngineFitInputs::observations_in_window()
    const {
    const auto all = observation_treatment::treated(
        obs_context_.observations(), config_);
    if (!(config_.fit_obs_years > 0.0)) return all;
    const double mjd_min = current_orbit_.epoch.mjd() -
                           config_.fit_obs_years * constants::DAYS_PER_YEAR;
    std::vector<OpticalObservation> used;
    for (const auto& o : all)
        if (o.time.mjd() >= mjd_min) used.push_back(o);
    if (config_.verbose)
        std::cout << "Filtro " << config_.fit_obs_years
                  << " anni: " << used.size() << " osservazioni su "
                  << all.size() << "\n";
    return used;
}

// Scatter of the residuals of each station for the starting orbit: the floor
// of the sigmas when a model removes AstDyS's night factor. Empty for veres,
// which keeps the .rwo sigmas.
observations::StationWeightTable EngineFit::station_scatter() {
    observations::StationWeightTable scatter;
    if (!config_.fit_station_floor ||
        !observation_treatment::uses_station_sigmas(config_) ||
        config_.fit_veres2017_sigmas)
        return scatter;
    for (const auto& r : orbit_residuals())
        scatter.add_residual(r.observatory_code,
                             observations::year_of(r.time.mjd()),
                             r.residual_ra.to_arcsec(),
                             r.residual_dec.to_arcsec());
    return scatter;
}

std::vector<OpticalObservation> EngineFitInputs::selected_observations() const {
    std::vector<OpticalObservation> used = observations_in_window();
    if (config_.fit_use_rwo_selection) {
        std::erase_if(used, [](const auto& o) {
            return o.astdys_selected && !*o.astdys_selected;
        });
    }
    return used;
}

// The block modes measure the error shared inside a night, so they start
// from the station sigmas with the floor but without the night factor that
// assumed it; the K mode corrects the sigmas of the first fit.
std::vector<OpticalObservation> EngineFitInputs::group_base_observations(
    const std::vector<OpticalObservation>& fitted,
    const observations::StationWeightTable& floors) const {
    using orbit_determination::GroupWeightingMode;
    if (config_.fit_group_weighting == GroupWeightingMode::OFF) return {};
    if (config_.fit_group_weighting == GroupWeightingMode::K) return fitted;
    std::vector<OpticalObservation> base = selected_observations();
    observations::raise_to_station_floors(base, floors);
    if (config_.fit_jackknife_covariance || config_.fit_cluster_covariance)
        orbit_determination::assign_jackknife_groups(base);
    verify_fit_observations(base);
    return base;
}

std::vector<OpticalObservation> EngineFitInputs::fit_observations(
    const observations::StationWeightTable& floors) const {
    std::vector<OpticalObservation> used = selected_observations();
    if (config_.fit_batch_deweighting) {
        const auto table = night_correlations(config_);
        const int inflated = observations::apply_night_weighting(
            used, {config_.fit_night_weighting, table ? &*table : nullptr,
                   &floors});
        if (config_.verbose)
            std::cout << "Pesi per notte: " << inflated
                      << " osservazioni deweighted\n";
    }
    if (config_.fit_jackknife_covariance || config_.fit_cluster_covariance)
        orbit_determination::assign_jackknife_groups(used);
    verify_fit_observations(used);
    return used;
}

// A new instance of the propagation's integrator, at the fit tolerance like
// the propagator (TolleranzaTemporanea), so that the partials and the
// residuals come from the same method.
std::shared_ptr<propagation::Integrator> EngineDynamics::stm_integrator() {
    if (!config_.stm.use_propagator_integrator) return nullptr;
    std::shared_ptr<propagation::Integrator> integrator = create_integrator();
    integrator->enable_variational_equations();
    if (config_.fit_tolerance > 0.0 && integrator->supports_tolerance())
        integrator->set_tolerance(config_.fit_tolerance);
    return integrator;
}

template <typename Frame>
OrbitDeterminationResult EngineFit::run_fit_in_frame() {
    // The partial derivatives do not need the precision of the final
    // propagation; with fit_tolerance = 0 the current tolerance stays.
    TolleranzaTemporanea guardia(
        propagator_ ? propagator_->get_integrator() : nullptr,
        config_.fit_tolerance);
    orbit_determination::OrbitFitter<Frame> fitter(ephemeris_, propagator_);
    fitter.configure_stm(config_.stm, stm_integrator());
    use_astrometric_places(fitter, config_, obs_context_.observations());
    const FitOptions options{fit_settings(), config_.fit_station_weights,
                             config_.fit_station_weight_min, config_.verbose};
    const auto initial_state = state_in_frame<Frame>(
        propagation::keplerian_to_cartesian<core::ECLIPJ2000>(current_orbit_));
    const auto floors = station_scatter();
    std::vector<OpticalObservation> used = fit_observations(floors);
    const auto result_dc = group_refit::with_group_pass(
        fitter, fit_with_station_weights(fitter, used, initial_state, options),
        {group_base_observations(used, floors), options.dc,
         config_.fit_group_weighting});
    current_orbit_ = propagation::cartesian_to_keplerian<core::ECLIPJ2000>(
        state_in_ecliptic<Frame>(result_dc.final_state));
    return fit_summary<Frame>(result_dc, current_orbit_);
}

OrbitDeterminationResult EngineFit::fit_orbit() {
    if (!has_orbit_ || obs_context_.observations().empty())
        throw std::runtime_error("No orbit or observations for fitting");
    if (config_.verbose)
        std::cout << "\n=== Differential Correction ===\nObservations: "
                  << obs_context_.observations().size() << "\n";
    last_result_ = (propagator_->settings().integrate_in_ecliptic)
                       ? run_fit_in_frame<core::ECLIPJ2000>()
                       : run_fit_in_frame<core::GCRF>();
    last_result_.gaia_target =
        gaia_target_diameter(config_, obs_context_.observations());
    return last_result_;
}

}  // namespace astdyn
