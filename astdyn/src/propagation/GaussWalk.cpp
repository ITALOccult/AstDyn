/**
 * @file GaussWalk.cpp
 * @brief Step size rules of the Gauss-Legendre integrator.
 */
#include "GaussWalk.hpp"

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/propagation/GaussCoefficients.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::propagation::gauss {

void clip_to_end(Walk& walk, double tf) {
    if (std::abs(tf - walk.t) < std::abs(walk.h)) walk.h = tf - walk.t;
}

void accept(Walk& walk, const StepTrial& trial, IntegrationStatistics& stats) {
    walk.y = trial.y_next;
    walk.t += walk.h;
    stats.num_steps++;
}

double iteration_scaled_step(double h, int iterations) {
    if (iterations < FAST_CONVERGENCE_ITERATIONS) return h * STEP_GROWTH;
    if (iterations > SLOW_CONVERGENCE_ITERATIONS) return h * STEP_SHRINK;
    return h;
}

double free_next_step(const Walk& walk, int iterations,
                      const GaussSettings& settings) {
    const double r_au = walk.y.head<SPACE_DIMENSIONS>().norm();
    const double base_h = std::abs(settings.initial_step_days) *
                          std::pow(r_au, SUNDMAN_EXPONENT);
    const double h = iteration_scaled_step(walk.h, iterations);
    return std::clamp(std::abs(h), settings.min_step_days,
                      std::min(settings.max_step_days, base_h * 2.0)) *
           walk.direction;
}

void record_step_size(IntegrationStatistics& stats, double h_abs) {
    if (stats.min_step_size == 0.0)
        stats.min_step_size = h_abs;
    else
        stats.min_step_size = std::min(stats.min_step_size, h_abs);
    stats.max_step_size = std::max(stats.max_step_size, h_abs);
}

}  // namespace astdyn::propagation::gauss
