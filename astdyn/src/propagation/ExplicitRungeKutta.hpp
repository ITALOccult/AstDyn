/**
 * @file ExplicitRungeKutta.hpp
 * @brief Integration state, step control and dense output shared by
 *        RK4Integrator and RKF78Integrator.
 */
#ifndef ASTDYN_SRC_PROPAGATION_EXPLICIT_RUNGE_KUTTA_HPP
#define ASTDYN_SRC_PROPAGATION_EXPLICIT_RUNGE_KUTTA_HPP

#include "astdyn/propagation/Integrator.hpp"

#include <utility>
#include <vector>

namespace astdyn::propagation::explicit_rk {

/// Time, state and step of an integration in progress, with the
/// counters that stop a runaway integration.
struct Walk {
    double t;
    Eigen::VectorXd y;
    double h;
    int iterations;
    int rejections;
};

/// Initial time and state of a dense output integration.
struct Start {
    double t0;
    const Eigen::VectorXd& y0;
};

/// One accepted step with the derivatives at both ends.
struct Segment {
    double ta, tb;
    Eigen::VectorXd ya, dya, yb, dyb;
};

/// 8th order solution of a step and its error against the 7th order one.
struct EmbeddedStep {
    Eigen::VectorXd y8;
    double rel_err;
};

/// Throws when the integration has run too many steps or rejections.
void verify_iteration_limits(int count, int rejections);

/// Largest component of |y8 - y7|, relative to max(|y|, |y8|, 1).
double error_norm(const Eigen::VectorXd& y, const Eigen::VectorXd& y7,
                  const Eigen::VectorXd& y8);

/// New step size from the ratio tolerance / error.
double scaled_step(double h_abs, double error_ratio);

/// Appends the current time and state to the history, if any.
void record(StepHistory* history, const Walk& walk);

/// Earliest and latest of t0 and the targets.
std::pair<double, double> target_range(double t0,
                                       const std::vector<double>& targets);

/// State at tf, interpolated within the segment that contains it.
Eigen::VectorXd dense_state(const std::vector<Segment>& segments, double tf,
                            const Start& start);

}  // namespace astdyn::propagation::explicit_rk

#endif  // ASTDYN_SRC_PROPAGATION_EXPLICIT_RUNGE_KUTTA_HPP
