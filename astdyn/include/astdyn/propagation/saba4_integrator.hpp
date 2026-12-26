/**
 * @file saba4_integrator.hpp
 * @brief SABA4 (Laskar & Robutel 2001) with a Keplerian drift and an adaptive
 * step
 *
 * H = H_Kepler(Sun) + eps H_pert. The drift is the exact two-body flow about
 * the central mass (GM = constants::GMS), the kick is the rest of the force
 * model. The error is O(eps h^8 + eps^2 h^2), so the method is high order only
 * because eps (planets, relativity, ...) is small; with a free-particle drift
 * it would be second order. State: one body, 6 components (no variational
 * equations).
 */

#ifndef SABA4_INTEGRATOR_HPP
#define SABA4_INTEGRATOR_HPP

#include "astdyn/propagation/Integrator.hpp"
#include <Eigen/Dense>
#include <vector>

namespace astdyn::propagation {

namespace saba4 {
struct Phase;
struct StepStart;
struct SplittingScheme;
}  // namespace saba4

/** @brief Split step of the method and control of its length. */
class SABA4Steps : public Integrator {
public:
    SABA4Steps(double initial_step = SABA4_DEFAULT_INITIAL_STEP_DAYS,
               double tolerance = SABA4_DEFAULT_TOLERANCE,
               double min_step = SABA4_DEFAULT_MIN_STEP_DAYS,
               double max_step = DEFAULT_MAX_STEP_DAYS);

protected:
    /// Force minus the central two-body term (the part integrated by the
    /// kicks).
    Eigen::VectorXd perturbing_force(const DerivativeFunction& f,
                                     const saba4::Phase& phase);
    /// One step of a drift-kick splitting scheme.
    Eigen::VectorXd split_step(const DerivativeFunction& f,
                               const Eigen::VectorXd& y,
                               saba4::StepStart start,
                               const saba4::SplittingScheme& scheme);
    double adapt_step_size(double h_current, double error_estimate) const;
    void check_step_limit(double t, double target) const;
    bool is_acceptable(const Eigen::VectorXd& y4, double err,
                       double h) const;
    /// Counts an accepted step of size h and moves walk past it.
    void accept_step(saba4::StepStart& walk, double h, double err);

    double h_initial_;
    double tolerance_;
    double h_min_;
    double h_max_;
};

class SABA4Integrator : public SABA4Steps {
public:
    using SABA4Steps::SABA4Steps;

    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0, double t0,
                              double tf) override;

    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         IntegrationSpan span, StepHistory& out) override;

    std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) override;

private:
    Eigen::VectorXd advance(const DerivativeFunction& f,
                            const Eigen::VectorXd& y, saba4::StepStart& walk,
                            double target);
};

}  // namespace astdyn::propagation

#endif  // SABA4_INTEGRATOR_HPP
