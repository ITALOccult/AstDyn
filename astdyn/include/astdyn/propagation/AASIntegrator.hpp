/**
 * @file AASIntegrator.hpp
 * @brief AAS (AstDyn-Adaptive Symplectic) integrator
 *
 * Symplectic Yoshida composition (order 4, or 6 by triple jump) with a
 * Sundman step from the local curvature of the central potential.
 */

#ifndef ASTDYN_AAS_INTEGRATOR_HPP
#define ASTDYN_AAS_INTEGRATOR_HPP

#include "astdyn/propagation/IntegratorDefaults.hpp"
#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Switch.hpp"
#include <Eigen/Dense>
#include <cstddef>
#include <vector>

namespace astdyn::propagation {

namespace aas {
struct Walk;
}

/// Bodies of the state and the central field that sets the step.
struct AASCentralField {
    std::vector<double> gms;  ///< GM of each body [AU^3/day^2]; [0] primary
    std::size_t n_bodies;     ///< bodies in the state vector
    double j2;                ///< J2 of the primary (0 = off)
    double r_eq;              ///< equatorial radius for J2 [AU]
};

/// Settings of AASIntegrator.
struct AASSettings {
    double precision;  ///< step parameter (smaller: shorter steps)
    int order;         ///< 6 (triple jump of Yoshida 4) or 4
    /// > 0: constant step (symplectic); 0: adaptive Sundman step.
    double fixed_step_days;
    /// Time-symmetric adaptive step (Hut, Makino & McMillan 1995).
    bool is_time_symmetric;
    AASCentralField field;
    /// With a 42-component state, the matrix is kicked with the variational
    /// equations that f returns (the caller's Jacobian, every force) instead
    /// of the Kepler Hessian of the primary; f then always receives the
    /// 42-component state.
    bool is_variational_from_field;
};

/// Compensated (Kahan) sums of the many small increments of q, p and t.
struct AASCompensation {
    Eigen::VectorXd q;
    Eigen::VectorXd p;
    double t = 0.0;
};

/** @brief Precision, step and order of the adaptive symplectic method. */
class AASConfiguration : public Integrator {
public:
    /// Order 6, no J2 (see set_central_body and set_order).
    AASConfiguration(double precision = AAS_DEFAULT_PRECISION,
                     std::vector<double> gms = std::vector<double>{
                         SUN_GM_AU3_DAY2});

    /// 4 or 6; throws std::invalid_argument otherwise.
    void set_order(int order);
    /// Constant step in days (> 0) instead of the adaptive one: with a
    /// constant step the composition is symplectic; the adaptive step is not.
    void set_fixed_step(double step_days) {
        settings_.fixed_step_days = step_days;
    }
    /// Time-symmetric adaptive step: h = eps (g(q_n) + g(q_n+1)) / 2, solved
    /// by iteration. Off: step from the start state only (not
    /// time-reversible).
    void set_time_symmetric_step(core::Switch symmetry) {
        settings_.is_time_symmetric = core::is_on(symmetry);
    }

    /// The matrix follows the caller's variational equations (one body).
    void enable_variational_equations() override {
        settings_.is_variational_from_field = true;
    }
    bool integrates_variational_equations() const override {
        return settings_.is_variational_from_field &&
               settings_.field.n_bodies == 1;
    }

    void set_precision(double p) { settings_.precision = p; }

protected:
    AASSettings settings_;
};

/**
 * @brief AstDyn-Adaptive Symplectic (AAS) Integrator
 *
 * Adapts the step to the local Hessian of the potential (spatial
 * curvature) rather than to the truncation error. With a fixed step the
 * composition is symplectic; the adaptive step is not, unless it is the
 * time-symmetric one.
 *
 * Defaults since 2026-12-05: order 6, precision 1e-2. Measured against
 * Horizons: (9091) after 3000 days 0.138 km in 0.81 s, (1566) Icarus 0.90
 * km in 4.05 s; order 4 at precision 1e-4 gave the same errors in 30 s and
 * 155 s.
 */
class AASIntegrator : public AASConfiguration {
public:
    using AASConfiguration::AASConfiguration;
    using AASConfiguration::set_time_symmetric_step;

    [[deprecated(
        "use set_time_symmetric_step(core::Switch); will be removed by "
        "2027-03-01")]]
    // uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
    void set_time_symmetric_step(bool on) {
        set_time_symmetric_step(core::Switch{on});
    }

    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0, double t0,
                              double tf) override;

    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         IntegrationSpan span, StepHistory& out) override;

    std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) override;
    void set_system_gms(const std::vector<double>& gms) {
        settings_.field.gms = gms;
        settings_.field.n_bodies = gms.size();
    }
    /// GM, J2 and equatorial radius of the primary (body 0).
    void set_central_body(double mu, double J2 = 0.0,
                          double R_eq = constants::R_SUN_AU);

private:
    /// Steps from walk.t toward @p target until reached or the step limit;
    /// with @p out, records every step.
    void travel(const DerivativeFunction& f, aas::Walk& walk, double target,
                StepHistory* out);
    AASCompensation compensation_;
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_AAS_INTEGRATOR_HPP
