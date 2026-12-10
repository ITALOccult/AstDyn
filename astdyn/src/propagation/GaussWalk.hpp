/**
 * @file GaussWalk.hpp
 * @brief State of a Gauss-Legendre integration between steps, and the step
 *        size rules.
 */
#ifndef ASTDYN_SRC_PROPAGATION_GAUSS_WALK_HPP
#define ASTDYN_SRC_PROPAGATION_GAUSS_WALK_HPP

#include "GaussPicard.hpp"

#include "astdyn/propagation/GaussIntegrator.hpp"

namespace astdyn::propagation::gauss {

/// Current time, state, next step and direction of the integration.
struct Walk {
    double t;
    Eigen::VectorXd y;
    double h;
    double direction;  ///< +1 forward, -1 backward
};

/// Shortens the step so that it does not go past @p tf.
void clip_to_end(Walk& walk, double tf);

/// Moves the walk to the end of a converged step.
void accept(Walk& walk, const StepTrial& trial, IntegrationStatistics& stats);

/// Grows or shrinks @p h by how many iterations the step needed.
double iteration_scaled_step(double h, int iterations);

/// Next step of integrate(): scaled by the iterations, limited by
/// the settings and by twice the r^1.5 step.
double free_next_step(const Walk& walk, int iterations,
                      const GaussSettings& settings);

/// Records a step size in the smallest and largest step statistics.
void record_step_size(IntegrationStatistics& stats, double h_abs);

}  // namespace astdyn::propagation::gauss

#endif  // ASTDYN_SRC_PROPAGATION_GAUSS_WALK_HPP
