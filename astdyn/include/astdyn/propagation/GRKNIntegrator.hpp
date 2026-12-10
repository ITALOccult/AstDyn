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
};

/// Runge-Kutta-Nystrom 6(4) integrator; a 42-component state carries the
/// state transition matrix after position and velocity.
class GRKNIntegrator : public Integrator {
public:
    explicit GRKNIntegrator(const GRKNSettings& settings = {});

    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0, double t0,
                              double tf) override;

    /// Records only the initial state (the steps are not recorded).
    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         IntegrationSpan span, StepHistory& out) override;

    /// Steps end exactly on each target; targets equal to the current time
    /// are returned without integrating.
    std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) override;

    void set_tolerance(double tol) override { settings_.tolerance = tol; }
    void set_min_step(double h) { settings_.min_step_days = h; }
    void set_max_step(double h) { settings_.max_step_days = h; }
    void set_central_body(double mu, double j2 = 0.0,
                          double r_eq = GRKN_CENTRAL_BODY_RADIUS_AU) {
        settings_.central_body = {mu, j2, r_eq};
    }

private:
    /// Integrates @p orbit to trip.t_end, recording the checkpoints.
    void travel(const DerivativeFunction& f, grkn::Orbit& orbit,
                grkn::Trip& trip);
    /// One step attempt (or a checkpoint at the current time).
    void advance(const DerivativeFunction& f, grkn::Orbit& orbit,
                 grkn::Trip& trip);
    /// Accepts or rejects a computed step by its error.
    void settle_step(grkn::Orbit& orbit, grkn::Trip& trip,
                     const grkn::StepPair& pair);
    /// Next step size after an accepted step.
    double next_step(const grkn::Orbit& orbit, const grkn::Trip& trip,
                     double err) const;

    GRKNSettings settings_;
    double err_prev_ = 1.0;
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_GRKN_INTEGRATOR_HPP
