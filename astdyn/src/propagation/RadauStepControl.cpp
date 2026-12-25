/**
 * @file RadauStepControl.cpp
 * @brief Richardson error estimate and step size control of Radau IIA.
 */
#include "RadauStepControl.hpp"

#include "StepSizeStatistics.hpp"
#include "astdyn/propagation/RadauCoefficients.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <utility>

namespace astdyn::propagation::radau {

namespace {

/// State after the step of @p problem; nothing when it does not converge.
std::optional<Eigen::VectorXd> solved_step(
    const NewtonContext& context,
    const Eigen::PartialPivLU<Eigen::MatrixXd>& lu,
    const StageProblem& problem) {
    StageSlopes k(STAGES);
    initial_guess(context, problem, k);
    if (!newton_iterations(context, lu, problem, k)) return std::nullopt;
    return full_step_state(problem, k);
}

/// Two steps of h/2 from the start of @p problem, if both converge.
std::optional<Eigen::VectorXd> two_half_steps(const NewtonContext& context,
                                              const Eigen::MatrixXd& jacobian,
                                              StageProblem problem) {
    const double hh = problem.h / 2.0;
    const auto lu = newton_matrix_lu(jacobian, hh);
    std::optional<Eigen::VectorXd> y_half = problem.y;
    for (int m = 0; m < 2 && y_half; ++m)
        y_half = solved_step(context, lu, {problem.t + m * hh, *y_half, hh});
    return y_half;
}

/// The error is within the tolerance, or the step cannot be shorter.
static bool is_within(const ErrorControl& control, double rel_err, double h) {
    return rel_err <= control.tolerance ||
           std::abs(h) <= control.min_step_days * MIN_STEP_SLACK;
}

}  // namespace

// I Radau IIA non hanno una coppia incorporata; il b_hat "crude" usato in
// precedenza dava una stima proporzionale ad h, che non si annullava mai.
StepEstimate richardson(const NewtonContext& context,
                        const Eigen::MatrixXd& jacobian, StageProblem problem,
                        const Eigen::VectorXd& y_full) {
    const auto y_half = two_half_steps(context, jacobian, problem);
    if (y_half && y_half->allFinite()) {
        // The accepted solution is the extrapolation y_half - y_err. Before
        // 2026-12-05 the full step was kept, with 32 times the estimated
        // error: on a two-body orbit, ten years, tolerance 1e-13, 4.15 km
        // from the exact solution (2.4e-4 km now; 0.13 km keeping y_half).
        const Eigen::VectorXd y_err = (y_full - *y_half) / RICHARDSON_DIVISOR;
        return {*y_half - y_err, y_err};
    }
    return {y_full, Eigen::VectorXd::Constant(
                        y_full.size(), std::numeric_limits<double>::max())};
}

double relative_error(const Eigen::VectorXd& y, const StepEstimate& estimate) {
    double rel_err = 0.0;
    for (int i = 0; i < y.size(); ++i) {
        const double scale_i =
            std::max({std::abs(y[i]), std::abs(estimate.y_new[i]), 1.0});
        const double error_i = std::abs(estimate.y_err[i]) / scale_i;
        rel_err = std::max(rel_err, error_i);
    }
    return rel_err;
}

double step_factor(double rel_err, double tolerance) {
    const double factor =
        STEP_SAFETY *
        std::pow(tolerance / (rel_err + ERROR_FLOOR), ERROR_EXPONENT);
    return std::min(STEP_FACTOR_MAX, std::max(STEP_FACTOR_MIN, factor));
}

StepLimits limits_for(double h, const RadauSettings& settings) {
    return {(h >= 0) ? 1.0 : -1.0, settings.min_step_days,
            settings.max_step_days};
}

StepVerdict judge_step(const NewtonContext& context,
                       const Eigen::MatrixXd& jacobian, const SolvedStep& step,
                       const ErrorControl& control) {
    auto estimate = richardson(context, jacobian, step.problem,
                               full_step_state(step.problem, step.k));
    const double rel_err = relative_error(step.problem.y, estimate);
    const bool is_accepted = is_within(control, rel_err, step.problem.h) &&
                             estimate.y_new.allFinite();
    return {std::move(estimate), step_factor(rel_err, control.tolerance),
            is_accepted};
}

void accept(Walk& walk, const Eigen::VectorXd& y_new,
            IntegrationStatistics& stats) {
    walk.t += walk.h;
    walk.y = y_new;
    stats.num_steps++;
    record_step_size(stats, std::abs(walk.h));
}

double next_step_after_accept(const Walk& walk, double factor,
                              const StepLimits& limits, double t_target) {
    double h = walk.h * factor;
    if (std::abs(h) > limits.max_step_days)
        h = limits.direction * limits.max_step_days;
    if (std::abs(t_target - walk.t) < std::abs(h)) h = t_target - walk.t;
    return h;
}

double step_after_reject(double h, double factor, const StepLimits& limits) {
    h *= factor;
    if (std::abs(h) < limits.min_step_days)
        h = limits.direction * limits.min_step_days;
    return h;
}

}  // namespace astdyn::propagation::radau
