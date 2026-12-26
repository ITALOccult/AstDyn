/**
 * @file GaussIntegrator.hpp
 * @brief Gauss-Legendre implicit symplectic integrator
 * @author AstDyn Team
 * @date 2025-12-09
 */

#ifndef ASTDYN_GAUSS_INTEGRATOR_HPP
#define ASTDYN_GAUSS_INTEGRATOR_HPP

#include "astdyn/propagation/IntegratorDefaults.hpp"
#include "Integrator.hpp"
#include <Eigen/Dense>

namespace astdyn::propagation {

namespace gauss {
struct Walk;
}

/// Settings of GaussIntegrator.
struct GaussSettings {
    double initial_step_days;  ///< first step (its sign is ignored)
    /// Relative tolerance of the Picard iteration of each step.
    double tolerance = GAUSS_DEFAULT_TOLERANCE;
    double min_step_days = DEFAULT_MIN_STEP_DAYS;  ///< smallest step
    double max_step_days = DEFAULT_MAX_STEP_DAYS;  ///< largest step
};

/** @brief Settings of the Gauss-Legendre integration. */
class GaussConfiguration : public Integrator {
public:
    /// Throws std::invalid_argument if the tolerance is not positive.
    explicit GaussConfiguration(const GaussSettings& settings);

    bool supports_tolerance() const override { return true; }
    void set_tolerance(double tol) override { settings_.tolerance = tol; }
    double tolerance() const override { return settings_.tolerance; }

protected:
    [[noreturn]] void throw_not_reached(double t, double target,
                                        const char* reason) const;

    GaussSettings settings_;
};

/**
 * @brief Gauss-Legendre implicit symplectic integrator
 *
 * Gauss-Legendre methods are implicit Runge-Kutta methods with
 * Gauss quadrature points. They are symplectic, meaning they
 * preserve the Hamiltonian structure of the system.
 *
 * Key features:
 * - Symplectic (preserves energy in Hamiltonian systems)
 * - Order 2s for s stages
 * - Excellent for long-term integrations (no secular drift)
 * - Requires solving implicit system at each step
 *
 * This implementation uses 3 stages (order 6); the stage equations are
 * solved by fixed-point (Picard) iteration.
 *
 * References:
 * - Hairer, Lubich, Wanner (2006) "Geometric Numerical Integration"
 * - Sanz-Serna & Calvo (1994) "Numerical Hamiltonian Problems"
 */
class GaussIntegrator : public GaussConfiguration {
public:
    using GaussConfiguration::GaussConfiguration;

    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0, double t0,
                              double tf) override;

    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         IntegrationSpan span, StepHistory& out) override;

    std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) override;

private:
    /// One step of integrate(): free step size, scaled with r^1.5.
    void take_free_step(const DerivativeFunction& f, gauss::Walk& walk,
                        double tf);
    /// One step of integrate_steps(); true if it was accepted.
    bool take_recorded_step(const DerivativeFunction& f, gauss::Walk& walk,
                            double tf);
    /// Integrates from walk.t to @p tf for integrate_at().
    void reach(const DerivativeFunction& f, gauss::Walk& walk, double tf);
    /// One step of integrate_at().
    void take_target_step(const DerivativeFunction& f, gauss::Walk& walk,
                          double tf);
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_GAUSS_INTEGRATOR_HPP
