/**
 * @file AASIntegrator.hpp
 * @brief AAS (AstDyn-Adaptive Symplectic) integrator
 *
 * Adaptive symplectic integrator of order 4 (Yoshida-based)
 * with a step size metric based on local potential curvature.
 */

#ifndef ASTDYN_AAS_INTEGRATOR_HPP
#define ASTDYN_AAS_INTEGRATOR_HPP

#include "astdyn/propagation/IntegratorDefaults.hpp"
#include <cstdlib>
#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/core/Constants.hpp"
#include <Eigen/Dense>
#include <vector>

namespace astdyn::propagation {

/**
 * @brief AstDyn-Adaptive Symplectic (AAS) Integrator
 *
 * An innovative symplectic integrator that adapts the step size based on
 * the local Hessian of the potential (spatial curvature) rather than
 * truncation error, preserving symplectic invariants while optimizing speed.
 */
class AASIntegrator : public Integrator {
public:
    /**
     * @brief Construct AAS Integrator
     *
     * @param precision Target precision metric (influences ds)
     * @param mu Gravitational parameter of the central body [AU^3/day^2]
     * @param J2 Zonal harmonic coefficient (optional)
     * @param R_eq Equatorial radius for J2 calculation [AU]
     * @param order 6 (default: triple jump of the Yoshida 4th-order scheme) or
     * 4
     *
     * Defaults since 2026-12-05: order 6, precision 1e-2. Measured against
     * Horizons: (9091) after 3000 days 0.138 km in 0.81 s, (1566) Icarus 0.90
     * km in 4.05 s; order 4 at precision 1e-4 gave the same errors in 30 s and
     * 155 s.
     */
    AASIntegrator(double precision = AAS_DEFAULT_PRECISION,
                  std::vector<double> gms = {SUN_GM_AU3_DAY2}, double J2 = 0.0,
                  double R_eq = SUN_EQUATORIAL_RADIUS_AU,
                  int order = AAS_DEFAULT_ORDER);

    /// Constant step in days (> 0) instead of the adaptive one: with a constant
    /// step the composition is symplectic; the adaptive step is not.
    void set_fixed_step(double step_days) { fixed_step_days_ = step_days; }
    /// Time-symmetric adaptive step (Hut, Makino & McMillan 1995): h = eps
    /// (g(q_n) + g(q_n+1)) / 2, solved by iteration. false: step from the start
    /// state only (not time-reversible).
    void set_time_symmetric_step(bool on) { time_symmetric_step_ = on; }

    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0, double t0,
                              double tf) override;

    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         double t0, double tf, std::vector<double>& t_out,
                         std::vector<Eigen::VectorXd>& y_out) override;

    std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) override;

    void set_precision(double p) { precision_ = p; }
    void set_system_gms(const std::vector<double>& gms) {
        gms_ = gms;
        n_bodies_ = gms.size();
    }
    void set_central_body(double mu, double J2 = 0.0,
                          double R_eq = constants::R_SUN_AU);

private:
    // Yoshida Order 4 Coefficients (Calculated in constructor)
    double w1, w0;
    double d1, d2;
    double c1, c2;

    double compute_modified_hamiltonian(const Eigen::VectorXd& q,
                                        const Eigen::VectorXd& p,
                                        double h) const;
    void symplectic_step(const DerivativeFunction& f, double t,
                         Eigen::VectorXd& q, Eigen::VectorXd& p,
                         Eigen::MatrixXd& phi, double ds);
    Eigen::Matrix3d compute_hessian(const Eigen::VectorXd& q) const;
    double compute_force_gradient(const Eigen::VectorXd& q) const;
    double compute_total_energy(const Eigen::VectorXd& q,
                                const Eigen::VectorXd& p) const;
    double estimate_step_size(const Eigen::VectorXd& q,
                              const Eigen::VectorXd& p, double target_dt) const;
    void split_state(const Eigen::VectorXd& y, Eigen::VectorXd& q,
                     Eigen::VectorXd& p) const;
    Eigen::VectorXd join_state(const Eigen::VectorXd& q,
                               const Eigen::VectorXd& p) const;
    Eigen::MatrixXd init_phi_from_state(const Eigen::VectorXd& y0) const;
    Eigen::VectorXd finalize_state_phi(const Eigen::VectorXd& q,
                                       const Eigen::VectorXd& p,
                                       const Eigen::MatrixXd& phi) const;
    void throw_if_not_reached(double t, double target) const;
    void reset_compensation(Eigen::Index n);
    static void compensated_add(Eigen::VectorXd& x, Eigen::VectorXd& c,
                                const Eigen::VectorXd& delta);
    void advance_time(double& t, double dt);
    Eigen::VectorXd kahan_q_, kahan_p_;
    double kahan_t_ = 0.0;

    double precision_;
    int order_ = AAS_DEFAULT_ORDER;
    double fixed_step_days_ =
        0.0;  ///< > 0: constant step (symplectic); 0: adaptive Sundman step
    bool time_symmetric_step_ = false;
    double sundman_step(const Eigen::VectorXd& q) const;
    double take_step(const DerivativeFunction& f, double t, Eigen::VectorXd& q,
                     Eigen::VectorXd& p, Eigen::MatrixXd& phi, double remaining,
                     double dir);
    std::vector<double> gms_;
    size_t n_bodies_ = 1;
    double j2_;
    double r_eq_;
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_AAS_INTEGRATOR_HPP
