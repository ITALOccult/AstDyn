/**
 * @file RadauIntegrator.cpp
 * @brief Radau IIA integrator (3 stages, order 5)
 * @author AstDyn Team
 * @date 2025-12-09
 *
 * References:
 * - Hairer & Wanner (1996) "Solving ODEs II: Stiff and DAE Problems"
 */

#include "astdyn/propagation/RadauIntegrator.hpp"

#include "RadauAttempts.hpp"
#include "RadauNewton.hpp"
#include "RadauStepControl.hpp"
#include "astdyn/propagation/RadauCoefficients.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace astdyn::propagation {

RadauConfiguration::RadauConfiguration(const RadauSettings& settings)
    : settings_(settings) {
    if (settings.tolerance <= 0.0) {
        throw std::invalid_argument("Tolerance must be positive");
    }
    if (settings.min_step_days <= 0.0 ||
        settings.max_step_days <= settings.min_step_days) {
        throw std::invalid_argument("Invalid step size bounds");
    }
    settings_.max_newton_iterations =
        std::min(std::max(settings.max_newton_iterations,
                          radau::MIN_NEWTON_ITERATIONS),
                 radau::MAX_NEWTON_ITERATIONS);
}

Eigen::VectorXd RadauIntegrator::integrate(const DerivativeFunction& f,
                                           const Eigen::VectorXd& y0, double t0,
                                           double tf) {
    stats_.reset();
    const double h0 =
        ((tf > t0) ? 1.0 : -1.0) * std::abs(settings_.initial_step_days);
    radau::Walk walk{t0, y0, h0};
    radau::Attempts attempts{h0};
    while (std::abs(tf - walk.t) > radau::END_TOLERANCE_DAYS)
        take_integrate_step(f, walk, attempts, tf);
    stats_.final_time = walk.t;
    return walk.y;
}

void RadauIntegrator::take_integrate_step(const DerivativeFunction& f,
                                          radau::Walk& walk,
                                          radau::Attempts& attempts,
                                          double tf) {
    const double candidate = radau::candidate_step(attempts);
    const auto size = radau::step_size_to(tf, walk, candidate);
    radau::count_attempt(attempts, walk);
    if (adaptive_step(f, walk, tf)) {
        radau::record_accepted(attempts, walk.h, size);
    } else {
        stats_.num_rejected_steps++;
        radau::record_rejected(attempts, walk.h);
    }
}

void RadauIntegrator::integrate_steps(const DerivativeFunction& f,
                                      const Eigen::VectorXd& y0,
                                      IntegrationSpan span, StepHistory& out) {
    stats_.reset();
    out.t.clear();
    out.y.clear();
    const double direction = (span.tf > span.t0) ? 1.0 : -1.0;
    radau::Walk walk{span.t0, y0,
                     std::abs(settings_.initial_step_days) * direction};
    out.t.push_back(walk.t);
    out.y.push_back(walk.y);
    while (std::abs(span.tf - walk.t) > radau::END_TOLERANCE_DAYS) {
        if (std::abs(span.tf - walk.t) < std::abs(walk.h))
            walk.h = span.tf - walk.t;
        if (adaptive_step(f, walk, span.tf)) {
            out.t.push_back(walk.t);
            out.y.push_back(walk.y);
        } else {
            stats_.num_rejected_steps++;
        }
    }
    stats_.final_time = walk.t;
}

std::vector<Eigen::VectorXd> RadauIntegrator::integrate_at(
    const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
    const std::vector<double>& t_targets) {
    stats_.reset();
    std::vector<Eigen::VectorXd> results;
    results.reserve(t_targets.size());
    radau::TargetWalk progress{{t0, y0, settings_.initial_step_days},
                               {settings_.initial_step_days}};
    for (double tf : t_targets) {
        while (std::abs(tf - progress.walk.t) > radau::END_TOLERANCE_DAYS)
            take_target_step(f, progress, tf);
        results.push_back(progress.walk.y);
    }
    stats_.final_time = progress.walk.t;
    return results;
}

void RadauIntegrator::take_target_step(const DerivativeFunction& f,
                                       radau::TargetWalk& target_walk,
                                       double tf) {
    auto& walk = target_walk.walk;
    const double direction = (tf > walk.t) ? 1.0 : -1.0;
    const double candidate =
        direction * std::abs(radau::candidate_step(target_walk.attempts));
    const auto size = radau::step_size_to(tf, walk, candidate);
    radau::count_attempt(target_walk.attempts, walk);
    // No target for the next step: shortened to land on tf it would become
    // the working step of the next target. Each attempt is clamped above.
    if (adaptive_step(f, walk, direction * radau::NO_TARGET)) {
        radau::record_accepted(target_walk.attempts, walk.h, size);
        return;
    }
    stats_.num_rejected_steps++;
    radau::record_rejected(target_walk.attempts, walk.h);
    if (std::abs(walk.h) < settings_.min_step_days)
        throw std::runtime_error("Radau: Step below h_min");
}

static radau::ErrorControl error_control_of(const RadauSettings& settings) {
    return {settings.tolerance, settings.min_step_days};
}

bool RadauIntegrator::adaptive_step(const DerivativeFunction& f,
                                    radau::Walk& walk, double t_target) {
    const radau::NewtonContext context{f, stats_,
                                       settings_.max_newton_iterations};
    radau::refresh_jacobian(jacobian_, context, walk);
    const radau::StageProblem problem{walk.t, walk.y, walk.h};
    radau::StageSlopes k(radau::STAGES);
    if (!radau::solve_stages_with_retry(jacobian_, context, problem, k)) {
        walk.h *= radau::NON_CONVERGED_STEP_FACTOR;
        return false;
    }
    const auto verdict = radau::judge_step(context, jacobian_, {problem, k},
                                           error_control_of(settings_));
    if (verdict.is_accepted) {
        radau::accept(walk, verdict.estimate.y_new, stats_);
        walk.h = radau::next_step_after_accept(
            walk, verdict.factor, radau::limits_for(problem.h, settings_),
            t_target);
    } else {
        walk.h = radau::step_after_reject(
            walk.h, verdict.factor, radau::limits_for(problem.h, settings_));
    }
    return verdict.is_accepted;
}

}  // namespace astdyn::propagation
