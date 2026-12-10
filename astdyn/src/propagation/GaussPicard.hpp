/**
 * @file GaussPicard.hpp
 * @brief One Gauss-Legendre step: stage equations solved by Picard iteration.
 */
#ifndef ASTDYN_SRC_PROPAGATION_GAUSS_PICARD_HPP
#define ASTDYN_SRC_PROPAGATION_GAUSS_PICARD_HPP

#include "astdyn/propagation/Integrator.hpp"

#include <Eigen/Dense>

namespace astdyn::propagation::gauss {

/// What a step needs besides the state: the field, its counters, the
/// tolerance of the iteration.
struct PicardContext {
    const DerivativeFunction& f;
    IntegrationStatistics& stats;
    double tolerance;
};

/// Time and state at the start of a step.
struct StepStart {
    double t;
    const Eigen::VectorXd& y;
};

/// Outcome of a step attempt; y_next is set only when it converged.
struct StepTrial {
    bool is_converged;
    int iterations;
    Eigen::VectorXd y_next;
};

/// Attempts a step of length @p h from @p start.
StepTrial try_step(const PicardContext& context, StepStart start, double h);

}  // namespace astdyn::propagation::gauss

#endif  // ASTDYN_SRC_PROPAGATION_GAUSS_PICARD_HPP
