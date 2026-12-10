#ifndef ASTDYN_ORBFIT_INTEGRATOR_HPP
#define ASTDYN_ORBFIT_INTEGRATOR_HPP

#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/propagation/IntegratorDefaults.hpp"
#include "astdyn/orbfit/integrator.h"
#include "astdyn/core/Types.hpp"
#include <Eigen/Dense>

namespace astdyn::propagation {

/**
 * @brief What the two OrbFit integrators share: integrate and
 * integrate_at on top of integrate_steps, step statistics and the
 * end-of-span check.
 */
class OrbFitIntegratorBase : public Integrator {
public:
    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0, double t0,
                              double tf) override;

    std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) override;

protected:
    /// Counts an accepted step of size @p h in the statistics.
    void record_accepted_step(double h);

    /// Throws when the step limit stopped the integration short of @p tf.
    static void require_reached(double t, double tf, double sign);
};

/**
 * @brief Adaptive Dormand-Prince RK45 integrator wrapped from OrbFit.
 *
 * Uses orbfit's `propagate` internal logic wrapped into AstDyn's `Integrator`
 * interface.
 */
class OrbFitDPIntegrator : public OrbFitIntegratorBase {
public:
    explicit OrbFitDPIntegrator(double initial_step = ORBFIT_INITIAL_STEP_DAYS,
                                double tolerance = ORBFIT_TOLERANCE,
                                double min_step = ORBFIT_MIN_STEP_DAYS,
                                double max_step = ORBFIT_MAX_STEP_DAYS)
        : h_init_(initial_step),
          tol_(tolerance),
          h_min_(min_step),
          h_max_(max_step) {}

    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         IntegrationSpan span, StepHistory& out) override;

private:
    struct Cursor;
    Cursor attempt_step(const DerivativeFunction& f, Cursor c,
                        StepHistory& out);

    double h_init_;
    double tol_;
    double h_min_;
    double h_max_;
};

/**
 * @brief Fixed-step RK4 integrator modeled after orbfit's `rk4_step`.
 */
class OrbFitRK4Integrator : public OrbFitIntegratorBase {
public:
    explicit OrbFitRK4Integrator(double step_size = ORBFIT_INITIAL_STEP_DAYS)
        : h_(step_size) {}

    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         IntegrationSpan span, StepHistory& out) override;

private:
    double h_;
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_ORBFIT_INTEGRATOR_HPP
