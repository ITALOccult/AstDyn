/**
 * @file GaussPicard.cpp
 * @brief Picard iteration of the Gauss-Legendre stage equations.
 */
#include "GaussPicard.hpp"

#include "astdyn/propagation/GaussCoefficients.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace astdyn::propagation::gauss {

namespace {

using StageSlopes = std::vector<Eigen::VectorXd>;

/// Every stage starts from the slope at the start of the step.
StageSlopes initial_slopes(const PicardContext& context, StepStart start) {
    StageSlopes k(STAGES);
    for (int i = 0; i < STAGES; ++i) {
        k[i] = context.f(start.t, start.y);
        context.stats.num_function_evals++;
    }
    return k;
}

Eigen::VectorXd stage_state(StepStart start, double h, const StageSlopes& k,
                            int stage) {
    Eigen::VectorXd y_stage = start.y;
    for (int j = 0; j < STAGES; ++j) y_stage += h * A[stage][j] * k[j];
    return y_stage;
}

/// Largest component-wise relative change between two slopes.
double slope_change(const Eigen::VectorXd& k_new, const Eigen::VectorXd& k_old,
                    double max_change) {
    for (int l = 0; l < k_new.size(); ++l) {
        const double scale_l = std::max(
            {std::abs(k_new[l]), std::abs(k_old[l]), SLOPE_SCALE_FLOOR});
        const double rel_change = std::abs(k_new[l] - k_old[l]) / scale_l;
        max_change = std::max(max_change, rel_change);
    }
    return max_change;
}

/// One Picard sweep over all stages; returns the largest relative change.
double picard_sweep(const PicardContext& context, StepStart start, double h,
                    StageSlopes& k) {
    StageSlopes k_new(STAGES);
    double max_change = 0.0;
    for (int i = 0; i < STAGES; ++i) {
        k_new[i] = context.f(start.t + C[i] * h, stage_state(start, h, k, i));
        context.stats.num_function_evals++;
        max_change = slope_change(k_new[i], k[i], max_change);
    }
    k = k_new;
    return max_change;
}

/// Iterates the stage slopes; returns the iterations, or -1 without
/// convergence.
int solve_stages(const PicardContext& context, StepStart start, double h,
                 StageSlopes& k) {
    for (int iters = 0; iters < MAX_PICARD_ITERATIONS; ++iters) {
        const double max_change = picard_sweep(context, start, h, k);
        if (max_change < context.tolerance) return iters;
        if (iters > DIVERGENCE_CHECK_ITERATIONS &&
            max_change > DIVERGENCE_CHANGE)
            return -1;
    }
    return -1;
}

Eigen::VectorXd advanced_state(StepStart start, double h,
                               const StageSlopes& k) {
    Eigen::VectorXd y_new = start.y;
    for (int i = 0; i < STAGES; ++i) y_new += h * B[i] * k[i];
    return y_new;
}

}  // namespace

StepTrial try_step(const PicardContext& context, StepStart start, double h) {
    StageSlopes k = initial_slopes(context, start);
    const int iterations = solve_stages(context, start, h, k);
    if (iterations < 0) return {false, iterations, {}};
    return {true, iterations, advanced_state(start, h, k)};
}

}  // namespace astdyn::propagation::gauss
