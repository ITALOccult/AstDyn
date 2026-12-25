/**
 * @file AstDynEngine.hpp
 * @brief Main OrbFit engine for orbit determination
 * @author ITALOccult AstDyn Team
 * @date 2025-11-24
 */

#ifndef ASTDYN_ORBFITENGINE_HPP
#define ASTDYN_ORBFITENGINE_HPP

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/GaiaFprMerge.hpp"
#include "astdyn/core/Dimensions.hpp"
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
#include "astdyn/core/Switch.hpp"
#include <memory>
#include <utility>
#include <vector>
#include <set>
#include <string>
#include <iostream>
#include <cstdlib>
#include <filesystem>
#include <system_error>

namespace astdyn {

/** @brief The observations loaded and the source of the Gaia ones. */
class EngineObservations {
public:
    /// Where the Gaia FPR file of an asteroid comes from (by default the
    /// Gaia archive behind the local cache); tests give one without network.
    void set_gaia_fpr_provider(gaia_fpr::Provider provider) {
        gaia_fpr_provider_ = std::move(provider);
    }
    void add_observation(const observations::OpticalObservation& obs);
    const std::vector<observations::OpticalObservation>& observations() const {
        return obs_context_.observations();
    }
    void clear_observations() { obs_context_.clear(); }

protected:
    observations::ObservationManager obs_context_;
    gaia_fpr::Provider gaia_fpr_provider_ = gaia_fpr::archive_provider();
};

/** @brief Configuration, ephemeris and integrators of the engine. */
class EngineIntegration : public EngineObservations {
public:
    const AstDynConfig& config() const { return config_; }
    void set_verbose(core::Switch progress) {
        config_.verbose = core::is_on(progress);
    }
    std::shared_ptr<propagation::Propagator> propagator() const {
        return propagator_;
    }
    std::shared_ptr<ephemeris::PlanetaryEphemeris> getEphemeris() const {
        return ephemeris_;
    }

protected:
    std::unique_ptr<propagation::Integrator> create_integrator();
    std::unique_ptr<propagation::Integrator> create_aas_integrator() const;
    void load_ephemeris_provider();

    AstDynConfig config_;
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris_;
    std::shared_ptr<propagation::Propagator> propagator_;
    bool ephemeris_loaded_ = false;
};

/** @brief State transition matrix and figures of the integration. */
class EngineDynamics : public EngineIntegration {
public:
    using EngineIntegration::set_verbose;
    [[deprecated(
        "use set_verbose(core::Switch); will be removed by 2027-03-01")]]
    // uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
    void set_verbose(bool verbose) {
        set_verbose(core::Switch{verbose});
    }
    /**
     * @brief Forces of the covariance transport: the configured ones, in the
     *        heliocentric ecliptic frame the variational equations use.
     */
    propagation::PropagatorSettings covariance_forces() const;

    /**
     * @brief Phi(t, t0) and the state at @p t from @p x0, with a new
     *        instance of the configured integrator (stm.integrator decides,
     *        as in the fit) and the Jacobian of covariance_forces() (or the
     *        numerical one when stm.jacobian = numerical). Map a covariance
     *        with STMResult::map_covariance.
     * @throws std::invalid_argument with stm.integrator = propagator and an
     *         integrator that cannot carry the matrix (RK4, SABA4).
     */
    orbit_determination::STMResult<core::ECLIPJ2000> transition_matrix(
        const physics::CartesianStateTyped<core::ECLIPJ2000>& x0,
        time::EpochTDB t);

    double shadow_hamiltonian_drift() const;
    long total_force_evaluations() const;

protected:
    std::shared_ptr<propagation::Integrator> stm_integrator();
};

/** @brief The current orbit and the settings that apply to it. */
class EngineOrbit : public EngineDynamics {
public:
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
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& orbit() const {
        return current_orbit_;
    }
    bool has_orbit() const { return has_orbit_; }

    void set_config(const AstDynConfig& config) {
        config_ = config;
        update_propagator();
    }
    void load_config(const std::string& oop_file);

protected:
    void update_propagator();
    std::unique_ptr<close_approach::CloseApproachDetector> ca_detector_;
    physics::KeplerianStateTyped<core::ECLIPJ2000> current_orbit_;
    bool has_orbit_ = false;

    void set_initial_orbit_ecl(
        const physics::KeplerianStateTyped<core::ECLIPJ2000>& elements);
};

/** @brief Observations and settings handed to the fit. */
class EngineFitInputs : public EngineOrbit {
public:
    /// Reads @p filename (.rwo or MPC) and adds the Gaia FPR astrometry
    /// that config().fit_gaia_fpr asks for (see GaiaFprMerge.hpp).
    /// @return how many observations were added.
    int load_observations(const std::string& filename);

protected:
    orbit_determination::DifferentialCorrectorSettings fit_settings() const;
    void set_nongrav_fit(
        orbit_determination::DifferentialCorrectorSettings& dc) const;
    std::vector<observations::OpticalObservation> observations_in_window()
        const;
    std::vector<observations::OpticalObservation> fit_observations(
        const observations::StationWeightTable& floors) const;
    std::vector<observations::OpticalObservation> selected_observations()
        const;
    std::vector<observations::OpticalObservation> group_base_observations(
        const std::vector<observations::OpticalObservation>& fitted,
        const observations::StationWeightTable& floors) const;
};

/** @brief Orbit determination and its last result. */
class EngineFit : public EngineFitInputs {
public:
    physics::KeplerianStateTyped<core::ECLIPJ2000>
    initial_orbit_determination();
    OrbitDeterminationResult fit_orbit();
    /// O - C of the loaded observations for the current orbit, computed as
    /// the fit computes them; the orbit does not change.
    std::vector<orbit_determination::ObservationResidual> orbit_residuals();
    const OrbitDeterminationResult& last_result() const { return last_result_; }

protected:
    template <typename Frame>
    OrbitDeterminationResult run_fit_in_frame();
    template <typename Frame>
    std::vector<orbit_determination::ObservationResidual> residuals_in_frame();
    observations::StationWeightTable station_scatter();
    OrbitDeterminationResult last_result_;
};

/** @brief Ephemerides, apparent places and approaches of the orbit. */
class EngineQueries : public EngineFit {
public:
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
};

/**
 * @brief Main engine class for high-level orbit operations
 */
class AstDynEngine : public EngineQueries {
public:
    AstDynEngine();
    explicit AstDynEngine(const AstDynConfig& config);

    void print_orbit_summary(std::ostream& os = std::cout) const;
    void print_residuals_summary(std::ostream& os = std::cout) const;
    void export_orbit(const std::string& filename,
                      const std::string& format = "oef");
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
std::string unknown_observatory_codes(
    const std::vector<observations::OpticalObservation>& observations);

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
        block.topLeftCorner<SPACE_DIMENSIONS, SPACE_DIMENSIONS>() = rotation;
        block.bottomRightCorner<SPACE_DIMENSIONS, SPACE_DIMENSIONS>() =
            rotation;
        return block * covariance * block.transpose();
    }
}

}  // namespace astdyn

#endif  // ASTDYN_ORBFITENGINE_HPP
