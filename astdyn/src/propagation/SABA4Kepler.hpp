/**
 * @file SABA4Kepler.hpp
 * @brief Keplerian drift and phase space of SABA4Integrator.
 */
#ifndef ASTDYN_SRC_PROPAGATION_SABA4_KEPLER_HPP
#define ASTDYN_SRC_PROPAGATION_SABA4_KEPLER_HPP

#include <Eigen/Dense>

#include <span>

namespace astdyn::propagation::saba4 {

/// Position, velocity and time inside one splitting step.
struct Phase {
    Eigen::VectorXd q;
    Eigen::VectorXd p;
    double tau;
};

/// Start time and size of a step [days].
struct StepStart {
    double t;
    double h;
};

/// Drift and kick fractions of a splitting scheme: drifts[0], then
/// kicks[i] followed by drifts[i + 1].
struct SplittingScheme {
    std::span<const double> drifts;
    std::span<const double> kicks;
};

/// Phase of the 6-component state y at time t; throws for other sizes.
Phase phase_of(const Eigen::VectorXd& y, double t);

/// The 6-component state of a phase.
Eigen::VectorXd state_of(const Phase& phase);

/// Exact two-body flow about the origin for dt days (Gauss f and g
/// functions); throws for an unbound orbit.
void kepler_drift(Eigen::VectorXd& q, Eigen::VectorXd& p, double dt);

}  // namespace astdyn::propagation::saba4

#endif  // ASTDYN_SRC_PROPAGATION_SABA4_KEPLER_HPP
