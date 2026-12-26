/**
 * @file RadauIntegrator.hpp
 * @brief Radau IIA implicit integrator (3 stages, order 5)
 * @author AstDyn Team
 * @date 2025-12-09
 *
 * Simplified Newton on the coupled stage system with a cached Jacobian,
 * error estimated by Richardson extrapolation on two half steps.
 *
 * References:
 * - Hairer & Wanner (1996) "Solving ODEs II: Stiff and DAE Problems"
 */

#ifndef ASTDYN_RADAU_INTEGRATOR_HPP
#define ASTDYN_RADAU_INTEGRATOR_HPP

#include "astdyn/propagation/IntegratorDefaults.hpp"
#include "Integrator.hpp"
#include <Eigen/Dense>

namespace astdyn::propagation {

namespace radau {
struct Walk;
struct Attempts;
struct TargetWalk;
}  // namespace radau

/// Settings of RadauIntegrator.
struct RadauSettings {
    double initial_step_days;  ///< first step (its sign is ignored)
    double tolerance = RADAU_DEFAULT_TOLERANCE;    ///< relative tolerance
    double min_step_days = DEFAULT_MIN_STEP_DAYS;  ///< smallest step
    double max_step_days = DEFAULT_MAX_STEP_DAYS;  ///< largest step
    /// Newton iteration limit (clamped to 2..10); each solve allows three
    /// times as many sweeps.
    int max_newton_iterations = RADAU_DEFAULT_NEWTON_ITERATIONS;
};

/** @brief Settings of the Radau integration. */
class RadauConfiguration : public Integrator {
public:
    /// Throws std::invalid_argument for a non-positive tolerance or invalid
    /// step bounds.
    explicit RadauConfiguration(const RadauSettings& settings);

    bool supports_tolerance() const override { return true; }
    void set_tolerance(double tol) override { settings_.tolerance = tol; }
    double tolerance() const override { return settings_.tolerance; }

    void set_max_newton_iter(int max_iter) {
        settings_.max_newton_iterations = max_iter;
    }
    int max_newton_iter() const { return settings_.max_newton_iterations; }

protected:
    RadauSettings settings_;
};

/**
 * @brief Radau IIA implicit integrator (3 stages, order 5)
 *
 * Radau IIA is an implicit Runge-Kutta method with excellent stability
 * properties (A-stable, stiffly accurate), suited for stiff problems and
 * long-term orbit propagation. At each step the stage equations are solved
 * by simplified Newton iteration on the coupled 3n x 3n system; the error
 * is estimated by Richardson extrapolation (two half steps) and the
 * extrapolated solution is kept.
 *
 * References:
 * - Hairer & Wanner (1996) "Solving Ordinary Differential Equations II"
 */
class RadauIntegrator : public RadauConfiguration {
public:
    using RadauConfiguration::RadauConfiguration;

    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0, double t0,
                              double tf) override;

    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         IntegrationSpan span, StepHistory& out) override;

    /// Adaptive steps toward each target, as in integrate(); the working
    /// step carries over from one target to the next.
    std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) override;

private:
    /// Attempts the step walk.h from walk.t; on return walk.h is the next
    /// step to try. True if the step was accepted.
    bool adaptive_step(const DerivativeFunction& f, radau::Walk& walk,
                       double t_target);
    /// One attempt of integrate(), with its pending-step bookkeeping.
    void take_integrate_step(const DerivativeFunction& f, radau::Walk& walk,
                             radau::Attempts& attempts, double tf);
    /// One attempt of integrate_at().
    void take_target_step(const DerivativeFunction& f,
                          radau::TargetWalk& target_walk, double tf);
    Eigen::MatrixXd jacobian_;  ///< Last computed Jacobian (reused)
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_RADAU_INTEGRATOR_HPP
