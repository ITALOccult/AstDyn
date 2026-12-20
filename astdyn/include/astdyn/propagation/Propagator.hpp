/**
 * @file Propagator.hpp
 * @brief Orbital propagation with n-body dynamics
 *
 * This module provides high-level orbital propagation using
 * numerical integrators. It handles:
 * - Two-body dynamics (Keplerian)
 * - N-body perturbations (planets)
 * - Relativistic corrections (optional)
 *
 * The propagator converts orbital elements to Cartesian state,
 * integrates the equations of motion, and converts back.
 */

#ifndef ASTDYN_PROPAGATOR_HPP
#define ASTDYN_PROPAGATOR_HPP

#include "astdyn/propagation/IntegratorDefaults.hpp"
#include "astdyn/propagation/OrbitalElements.hpp"
#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/propagation/PropagatorSettings.hpp"
#include "astdyn/propagation/ForceField.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/ephemeris/AsteroidPerturbations.hpp"
#include "astdyn/core/physics_state.hpp"
#include <memory>

namespace astdyn::propagation {

/**
 * @brief Orbital propagator class
 *
 * Propagates orbits using numerical integration of equations of motion.
 * Handles n-body perturbations from planets.
 *
 * Example usage:
 * @code
 *   // Create ephemeris and integrator
 *   auto ephem = std::make_shared<PlanetaryEphemeris>();
 *   auto integrator = std::make_unique<RKF78Integrator>(0.1, 1e-12);
 *
 *   // Create propagator
 *   Propagator prop(std::move(integrator), ephem);
 *
 *   // Propagate orbit
 *   KeplerianElements initial = ...;
 *   KeplerianElements final = prop.propagate_keplerian(initial, target_mjd);
 * @endcode
 */
class Propagator {
public:
    /**
     * @brief Construct propagator
     *
     * @param integrator Numerical integrator (RK4, RKF78, etc.)
     * @param ephemeris Planetary ephemeris for perturbations
     * @param settings Propagation settings
     */
    Propagator(std::shared_ptr<Integrator> integrator,
               std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris,
               const PropagatorSettings& settings = PropagatorSettings());

    /**
     * @brief Propagate Keplerian state
     *
     * @param initial Initial Keplerian state (strongly-typed)
     * @param target_time Target epoch (time::EpochTDB)
     * @return Keplerian state at target epoch in the same reference frame
     */
    template <typename Frame>
    physics::KeplerianStateTyped<Frame> propagate_keplerian(
        const physics::KeplerianStateTyped<Frame>& initial,
        time::EpochTDB target_time);

    /**
     * @brief Propagate Cartesian state to target epoch
     *
     * @param initial Initial Cartesian state (strongly-typed, SI units
     * internally)
     * @param target_time Target epoch (time::EpochTDB)
     * @return Cartesian state at target epoch
     */
    template <typename Frame>
    physics::CartesianStateTyped<Frame> propagate_cartesian(
        const physics::CartesianStateTyped<Frame>& initial,
        time::EpochTDB target_time);

    template <typename Frame>
    std::vector<physics::CartesianStateTyped<Frame>> propagate_ephemeris(
        const physics::CartesianStateTyped<Frame>& initial,
        const std::vector<time::EpochTDB>& target_times);

    /**
     * @brief Get integrator statistics from last propagation
     */
    const IntegrationStatistics& statistics() const {
        return integrator_->statistics();
    }

    /**
     * @brief Update propagation settings (invalidates force field cache)
     */
    void set_settings(const PropagatorSettings& settings) {
        settings_ = settings;
        force_field_.reset();  // Rebuild on next compute_derivatives()
    }

    const PropagatorSettings& settings() const { return settings_; }
    PropagatorSettings& settings() { return settings_; }

    /// A1, A2, A3 [au/day^2] of the non-gravitational acceleration from now
    /// on, as an orbit fit moves them: the perturbers stay loaded.
    void set_nongrav(const Eigen::Vector3d& a_au_d2) {
        settings_.include_yarkovsky = true;
        settings_.yarkovsky_a1 = a_au_d2(0);
        settings_.yarkovsky_a2 = a_au_d2(1);
        settings_.yarkovsky_a3 = a_au_d2(2);
        if (force_field_) force_field_->update_settings(settings_);
    }

    /**
     * @brief Get the underlying integrator
     */
    std::shared_ptr<Integrator> get_integrator() const { return integrator_; }

    /// The force model of compute_derivatives(), built on first use: the
    /// state transition matrix differentiates exactly these forces.
    const ForceField& force_field();

    /**
     * @brief Get the ephemeris provider
     */
    std::shared_ptr<ephemeris::PlanetaryEphemeris> get_ephemeris() const {
        return ephemeris_;
    }

    /**
     * @brief Compute accelerations for equations of motion
     *
     * Computes d²r/dt² from gravitational forces.
     * Exposed for use in State Transition Matrix calculations.
     *
     * @param t Time (MJD TDB)
     * @param state State vector [x, y, z, vx, vy, vz] in AU, AU/day
     * @return Derivative [vx, vy, vz, ax, ay, az]
     */
    Eigen::VectorXd compute_derivatives(time::EpochTDB t,
                                        const Eigen::VectorXd& state);

    /**
     * @brief Raw core integration using untyped Eigen arrays.
     *
     * State is strictly maintained in AU and AU/day to ensure integrator
     * precision and preventing floating point tolerance blowups seen with
     * meters.
     */
    Eigen::VectorXd integrate_raw_au(const Eigen::VectorXd& y0_au,
                                     double t0_mjd, double tf_mjd);

    std::vector<Eigen::VectorXd> integrate_raw_au_batch(
        const Eigen::VectorXd& y0_au, double t0_mjd,
        const std::vector<double>& tf_mjds);

private:
    /// States at @p times, from ecliptic AU/day vectors, in @p Frame.
    template <typename Frame>
    static std::vector<physics::CartesianStateTyped<Frame>> states_in_frame(
        const std::vector<time::EpochTDB>& times,
        const std::vector<Eigen::VectorXd>& states_au,
        physics::GravitationalParameter gm);

    void update_force_cache(time::EpochTDB t);

    void setup_asteroid_perturbations();

    Eigen::Vector3d compute_n_body_acceleration(
        const Eigen::Vector3d& position);

    Eigen::Vector3d compute_harmonic_acceleration(
        const Eigen::Vector3d& position, time::EpochTDB t);
    Eigen::Vector3d compute_earth_j2(const Eigen::Vector3d& pos,
                                     time::EpochTDB t);
    Eigen::Vector3d compute_sun_j2(const Eigen::Vector3d& pos);

    Eigen::Vector3d compute_non_gravitational_acceleration(
        const Eigen::Vector3d& position, const Eigen::Vector3d& velocity,
        time::EpochTDB t);

    Eigen::Vector3d relativistic_correction(
        const Eigen::Vector3d& position, const Eigen::Vector3d& velocity) const;

    std::shared_ptr<Integrator> integrator_;
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris_;
    std::shared_ptr<ephemeris::AsteroidPerturbations> asteroids_;
    std::shared_ptr<ForceField>
        force_field_;  ///< Persistent force field (avoids re-loading asteroid
                       ///< files)
    PropagatorSettings settings_;
    Eigen::Matrix3d mat_ecl_;  ///< Cached rotation matrix J2000 -> Ecliptic

    // Cache for force evaluations
    time::EpochTDB last_t_cache_;
    Eigen::Vector3d last_sun_pos_bary_cache_;
    struct PlanetStateCache {
        ephemeris::CelestialBody body;
        Eigen::Vector3d pos_bary_au;
    };
    PlanetStateCache planet_cache_[PLANET_CACHE_SLOTS];  // no allocations
};

class TwoBodyPropagator {
public:
    /**
     * @brief Propagate using Keplerian motion
     *
     * @param initial Initial Keplerian elements (typed)
     * @param target_time Target epoch
     * @return Keplerian elements at target (only M changes)
     */
    template <typename Frame>
    static physics::KeplerianStateTyped<Frame> propagate(
        const physics::KeplerianStateTyped<Frame>& initial,
        time::EpochTDB target_time) {
        double dt_days = target_time.mjd() - initial.epoch.mjd();
        double a_au = initial.a.to_au();
        double mu_au_d2 = initial.gm.to_au3_d2();

        // n = sqrt(mu / a^3) in rad/day
        double n = std::sqrt(mu_au_d2 / (a_au * a_au * a_au));

        double m_new = initial.M.to_rad() + n * dt_days;

        // Normalize M to [0, 2pi]
        m_new = std::fmod(m_new, constants::TWO_PI);
        if (m_new < 0) m_new += constants::TWO_PI;

        auto result = initial;
        result.epoch = target_time;
        result.M = astrometry::Angle::from_rad(m_new);
        return result;
    }

    /**
     * @brief Compute mean anomaly at epoch from initial state
     *
     * @param initial Initial elements (typed)
     * @param target_time Target epoch
     * @return Mean anomaly at target epoch [rad]
     */
    template <typename Frame>
    static double mean_anomaly_at_epoch(
        const physics::KeplerianStateTyped<Frame>& initial,
        time::EpochTDB target_time) {
        return propagate(initial, target_time).M.to_rad();
    }
};

// ============================================================================
// Template Implementations (AstDyn beta 0.9 wrappers)
// ============================================================================

template <typename Frame>
physics::CartesianStateTyped<Frame> Propagator::propagate_cartesian(
    const physics::CartesianStateTyped<Frame>& initial,
    time::EpochTDB target_time) {
    // === ENTRY POINT SI/AnyFrame -> AU/ECLIPJ2000 ===
    // 1. Transform to ECLIPJ2000 and AU/day for numeric stability
    auto initial_ecl = initial.template cast_frame<core::ECLIPJ2000>();
    Eigen::VectorXd y0_au = initial_ecl.to_eigen_au_aud();

    // 2. Perform raw integration in AU/day/Ecliptic/MJD
    Eigen::VectorXd yf_au =
        integrate_raw_au(y0_au, initial.epoch.mjd(), target_time.mjd());

    // === EXIT POINT AU/ECLIPJ2000 -> SI/AnyFrame ===
    // 3. Transform back to SI and the requested Frame
    auto final_ecl =
        physics::CartesianStateTyped<core::ECLIPJ2000>::from_au_aud(
            target_time, yf_au, initial.gm);

    return final_ecl.template cast_frame<Frame>();
}

template <typename Frame>
std::vector<physics::CartesianStateTyped<Frame>> Propagator::states_in_frame(
    const std::vector<time::EpochTDB>& times,
    const std::vector<Eigen::VectorXd>& states_au,
    physics::GravitationalParameter gm) {
    std::vector<physics::CartesianStateTyped<Frame>> results;
    results.reserve(times.size());
    for (size_t i = 0; i < times.size(); ++i) {
        auto state_ecl =
            physics::CartesianStateTyped<core::ECLIPJ2000>::from_au_aud(
                times[i], states_au[i], gm);
        results.push_back(state_ecl.template cast_frame<Frame>());
    }
    return results;
}

template <typename Frame>
std::vector<physics::CartesianStateTyped<Frame>>
Propagator::propagate_ephemeris(
    const physics::CartesianStateTyped<Frame>& initial,
    const std::vector<time::EpochTDB>& target_times) {
    if (target_times.empty()) return {};

    // 1. Convert initial state to AU/Ecliptic
    auto initial_ecl = initial.template cast_frame<core::ECLIPJ2000>();
    Eigen::VectorXd y0_au = initial_ecl.to_eigen_au_aud();

    // 2. Prepare target MJD list
    std::vector<double> mjds;
    mjds.reserve(target_times.size());
    for (const auto& t : target_times) mjds.push_back(t.mjd());

    // 3. Perform batch integration
    auto results_au = integrate_raw_au_batch(y0_au, initial.epoch.mjd(), mjds);

    // 4. Convert back to requested frame and SI
    return states_in_frame<Frame>(target_times, results_au, initial.gm);
}

template <typename Frame>
physics::KeplerianStateTyped<Frame> Propagator::propagate_keplerian(
    const physics::KeplerianStateTyped<Frame>& initial,
    time::EpochTDB target_time) {
    // 1. Convert to Cartesian (Type Safe)
    auto cart_initial = keplerian_to_cartesian(initial);

    // 2. Propagate Cartesian
    auto cart_final = propagate_cartesian(cart_initial, target_time);

    // 3. Convert back to Keplerian (Type Safe)
    return cartesian_to_keplerian<Frame>(cart_final);
}

}  // namespace astdyn::propagation

#endif  // ASTDYN_PROPAGATOR_HPP
