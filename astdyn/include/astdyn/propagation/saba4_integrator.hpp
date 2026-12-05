/**
 * @file saba4_integrator.hpp
 * @brief SABA4 (Laskar & Robutel 2001) with a Keplerian drift and an adaptive step
 *
 * H = H_Kepler(Sun) + eps H_pert. The drift is the exact two-body flow about the
 * central mass (GM = constants::GMS), the kick is the rest of the force model.
 * The error is O(eps h^8 + eps^2 h^2), so the method is high order only because
 * eps (planets, relativity, ...) is small; with a free-particle drift it would be
 * second order. State: one body, 6 components (no variational equations).
 */

#ifndef SABA4_INTEGRATOR_HPP
#define SABA4_INTEGRATOR_HPP

#include "astdyn/propagation/Integrator.hpp"
#include <Eigen/Dense>
#include <vector>

namespace astdyn::propagation {

class SABA4Integrator : public Integrator {
public:

    SABA4Integrator(double initial_step = 1.0,
                    double tolerance = 1e-6,
                    double min_step = 1e-6,
                    double max_step = 100.0);

    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0,
                              double t0, double tf) override;

    void integrate_steps(const DerivativeFunction& f,
                         const Eigen::VectorXd& y0,
                         double t0, double tf,
                         std::vector<double>& t_out,
                         std::vector<Eigen::VectorXd>& y_out) override;

    std::vector<Eigen::VectorXd> integrate_at(const DerivativeFunction& f,
                                             const Eigen::VectorXd& y0,
                                             double t0,
                                             const std::vector<double>& t_targets) override;

    // Use base class statistics() and reset_statistics()

private:
    static constexpr int num_c_ = 4;
    static constexpr int num_d_ = 4;
    static const double c_coeffs_[num_c_];
    static const double d_coeffs_[num_d_];

    Eigen::VectorXd saba4_step(const DerivativeFunction& f,
                               const Eigen::VectorXd& y,
                               double t, double h);

    Eigen::VectorXd saba2_step(const DerivativeFunction& f,
                               const Eigen::VectorXd& y,
                               double t, double h);

    void split_state(const Eigen::VectorXd& y,
                     Eigen::VectorXd& q, Eigen::VectorXd& p) const;
    Eigen::VectorXd join_state(const Eigen::VectorXd& q,
                               const Eigen::VectorXd& p) const;

    Eigen::VectorXd compute_force(const DerivativeFunction& f,
                                  double t,
                                  const Eigen::VectorXd& q,
                                  const Eigen::VectorXd& p) const;

    double adapt_step_size(double h_current,
                          double error_estimate,
                          bool last_accepted);

    double compute_energy(const Eigen::VectorXd& y) const;

    /// Exact two-body flow (elliptic orbits) about the origin for dt days.
    void kepler_drift(Eigen::VectorXd& q, Eigen::VectorXd& p, double dt) const;
    /// Force minus the central two-body term (the part integrated by the kicks).
    Eigen::VectorXd perturbing_force(const DerivativeFunction& f, double t,
                                     const Eigen::VectorXd& q, const Eigen::VectorXd& p) const;
    Eigen::VectorXd advance(const DerivativeFunction& f, const Eigen::VectorXd& y, double& t, double& h, double target);

    double h_initial_;
    double tolerance_;
    double h_min_;
    double h_max_;

    double initial_energy_ = 0.0;
};

} // namespace astdyn::propagation

#endif // SABA4_INTEGRATOR_HPP
