/**
 * @file GRKNIntegrator.hpp
 * @brief GRKN: Generalized Runge-Kutta-Nyström integrator, pair 6(4)
 *
 * Implements the RKN6(4)6FM formula of Dormand, El-Mikkawy & Prince (1987),
 * Table 5, IMA J. Numer. Anal. 7, 235–250.
 *
 * Key properties:
 *   - Order 6 for position (y),  order 4 for velocity (y')
 *   - 6 stages, all evaluated at every step
 *   - Designed for  y'' = f(x, y); small velocity-dependent terms are
 *     evaluated with a first-order stage velocity
 *   - Embedded 4th-order pair for adaptive step control
 */

#ifndef ASTDYN_GRKN_INTEGRATOR_HPP
#define ASTDYN_GRKN_INTEGRATOR_HPP

#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/propagation/IntegratorDefaults.hpp"
#include "astdyn/propagation/GRKNCoefficients.hpp"
#include <Eigen/Dense>
#include <vector>

namespace astdyn::propagation {

namespace grkn {
struct Orbit;
struct Trip;
struct StepPair;
}  // namespace grkn

/// Central body of the variational equations (the state transition matrix
/// is propagated with its Keplerian + J2 Hessian).
struct GRKNCentralBody {
    double gm_au3_day2 = SUN_GM_AU3_DAY2;  ///< GM [AU^3/day^2]
    double j2 = 0.0;                       ///< J2 (0 = off)
    double equatorial_radius_au = SUN_EQUATORIAL_RADIUS_AU;  ///< for J2
};

/// Settings of GRKNIntegrator.
struct GRKNSettings {
    /// Mixed absolute and relative tolerance on the position.
    double tolerance = GRKN_DEFAULT_TOLERANCE;
    double initial_step_days = grkn::DEFAULT_INITIAL_STEP_DAYS;
    double min_step_days = DEFAULT_MIN_STEP_DAYS;  ///< smallest step
    double max_step_days = DEFAULT_MAX_STEP_DAYS;  ///< largest step
    GRKNCentralBody central_body;
    /// With a 42-component state, the matrix follows the variational
    /// equations that f returns (the caller's Jacobian, every force) through
    /// the same Nystrom stages, instead of central_body's Hessian; f then
    /// always receives the 42-component state.
    bool is_variational_from_field = false;
};

/** @brief Tolerance, steps and central body of the integration. */
class GRKNConfiguration : public Integrator {
public:
    explicit GRKNConfiguration(const GRKNSettings& settings = GRKNSettings{});

    void set_tolerance(double tol) override { settings_.tolerance = tol; }
    void enable_variational_equations() override {
        settings_.is_variational_from_field = true;
    }
    bool integrates_variational_equations() const override {
        return settings_.is_variational_from_field;
    }
    void set_min_step(double h) { settings_.min_step_days = h; }
    void set_max_step(double h) { settings_.max_step_days = h; }
    void set_central_body(double mu, double j2 = 0.0,
                          double r_eq = GRKN_CENTRAL_BODY_RADIUS_AU) {
        settings_.central_body = {mu, j2, r_eq};
    }

protected:
    GRKNSettings settings_;
};

/** @brief One adaptive step of the Nystrom pair. */
class GRKNStepper : public GRKNConfiguration {
public:
    using GRKNConfiguration::GRKNConfiguration;

protected:
    /// One step attempt (or a checkpoint at the current time).
    void advance(const DerivativeFunction& f, grkn::Orbit& orbit,
                 grkn::Trip& trip);
    /// Accepts or rejects a computed step by its error.
    void settle_step(grkn::Orbit& orbit, grkn::Trip& trip,
                     const grkn::StepPair& pair);
    /// The step pair of length @p h from @p orbit.
    grkn::StepPair step_pair(const DerivativeFunction& f,
                             const grkn::Orbit& orbit, double h) const;
    /// Advances the matrix of @p orbit over the accepted step.
    void advance_orbit_matrix(grkn::Orbit& orbit, const grkn::StepPair& pair,
                              double h) const;
    /// Next step size after an accepted step.
    double next_step(const grkn::Orbit& orbit, const grkn::Trip& trip,
                     double err) const;

    double err_prev_ = 1.0;  ///< error of the last accepted step
};

/// Runge-Kutta-Nystrom 6(4) integrator; a 42-component state carries the
/// state transition matrix after position and velocity.
class GRKNIntegrator : public GRKNStepper {
public:
    using GRKNStepper::GRKNStepper;

    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0, double t0,
                              double tf) override;

    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         IntegrationSpan span, StepHistory& out) override;

    /// Steps end exactly on each target; targets equal to the current time
    /// are returned without integrating.
    std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) override;

private:
    /// States at @p times, all on one side of @p orbit and going away.
    std::vector<Eigen::VectorXd> states_at(const DerivativeFunction& f,
                                           grkn::Orbit orbit,
                                           const std::vector<double>& times);
    /// Integrates @p orbit to trip.t_end, recording the checkpoints.
    void travel(const DerivativeFunction& f, grkn::Orbit& orbit,
                grkn::Trip& trip);
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_GRKN_INTEGRATOR_HPP
