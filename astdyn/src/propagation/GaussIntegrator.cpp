/**
 * @file GaussIntegrator.cpp
 * @brief Gauss-Legendre integrator for long-term propagation
 * @author AstDyn Team
 * @date 2025-12-09
 *
 * The three public entry points keep their own step policies: integrate()
 * scales the step with r^1.5, integrate_steps() keeps it fixed and
 * integrate_at() lets it follow the convergence of the iteration.
 */

#include "astdyn/propagation/GaussIntegrator.hpp"

#include "GaussPicard.hpp"
#include "GaussWalk.hpp"
#include "StepSizeStatistics.hpp"
#include "astdyn/propagation/GaussCoefficients.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace astdyn::propagation {

GaussConfiguration::GaussConfiguration(const GaussSettings& settings)
    : settings_(settings) {
    if (settings.tolerance <= 0.0) {
        throw std::invalid_argument("Tolerance must be positive");
    }
}

Eigen::VectorXd GaussIntegrator::integrate(const DerivativeFunction& f,
                                           const Eigen::VectorXd& y0, double t0,
                                           double tf) {
    stats_.reset();
    const double direction = (tf > t0) ? 1.0 : -1.0;
    gauss::Walk walk{t0, y0, std::abs(settings_.initial_step_days) * direction,
                     direction};
    while (std::abs(tf - walk.t) > gauss::END_TOLERANCE_DAYS)
        take_free_step(f, walk, tf);
    stats_.final_time = walk.t;
    return walk.y;
}

void GaussIntegrator::take_free_step(const DerivativeFunction& f,
                                     gauss::Walk& walk, double tf) {
    gauss::clip_to_end(walk, tf);
    const auto trial = gauss::try_step({f, stats_, settings_.tolerance},
                                       {walk.t, walk.y}, walk.h);
    if (!trial.is_converged || !walk.y.allFinite()) {
        walk.h *= gauss::STEP_HALVING;
        // Before 2026-12-05 this was a silent break: the state of time t
        // was returned for the requested tf.
        if (std::abs(walk.h) < settings_.min_step_days)
            throw_not_reached(walk.t, tf, "step below h_min");
        stats_.num_rejected_steps++;
        return;
    }
    gauss::accept(walk, trial, stats_);
    walk.h = gauss::free_next_step(walk, trial.iterations, settings_);
    record_step_size(stats_, std::abs(walk.h));
    if (stats_.num_steps > gauss::MAX_STEPS)
        throw_not_reached(walk.t, tf, "more than 1e6 steps");
}

void GaussIntegrator::integrate_steps(const DerivativeFunction& f,
                                      const Eigen::VectorXd& y0,
                                      IntegrationSpan span, StepHistory& out) {
    stats_.reset();
    out.t.clear();
    out.y.clear();
    const double direction = (span.tf > span.t0) ? 1.0 : -1.0;
    gauss::Walk walk{span.t0, y0,
                     std::abs(settings_.initial_step_days) * direction,
                     direction};
    out.t.push_back(walk.t);
    out.y.push_back(walk.y);
    while (std::abs(span.tf - walk.t) > gauss::END_TOLERANCE_DAYS) {
        if (!take_recorded_step(f, walk, span.tf)) continue;
        out.t.push_back(walk.t);
        out.y.push_back(walk.y);
    }
    stats_.final_time = walk.t;
}

bool GaussIntegrator::take_recorded_step(const DerivativeFunction& f,
                                         gauss::Walk& walk, double tf) {
    gauss::clip_to_end(walk, tf);
    const auto trial = gauss::try_step({f, stats_, settings_.tolerance},
                                       {walk.t, walk.y}, walk.h);
    if (trial.is_converged) {
        gauss::accept(walk, trial, stats_);
        return true;
    }
    if (std::abs(walk.h) <= settings_.min_step_days)
        throw std::runtime_error("GaussIntegrator failed to converge at h_min");
    walk.h *= gauss::STEP_HALVING;
    if (std::abs(walk.h) < settings_.min_step_days)
        walk.h = walk.direction * settings_.min_step_days;
    stats_.num_rejected_steps++;
    return false;
}

std::vector<Eigen::VectorXd> GaussIntegrator::integrate_at(
    const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
    const std::vector<double>& t_targets) {
    stats_.reset();
    std::vector<Eigen::VectorXd> results;
    results.reserve(t_targets.size());
    gauss::Walk walk{t0, y0, settings_.initial_step_days, 1.0};
    for (double tf : t_targets) {
        reach(f, walk, tf);
        results.push_back(walk.y);
    }
    stats_.final_time = walk.t;
    return results;
}

void GaussIntegrator::reach(const DerivativeFunction& f, gauss::Walk& walk,
                            double tf) {
    if (std::abs(tf - walk.t) < gauss::END_TOLERANCE_DAYS) return;
    walk.direction = (tf > walk.t) ? 1.0 : -1.0;
    walk.h = std::abs(walk.h) * walk.direction;
    while (std::abs(tf - walk.t) > gauss::END_TOLERANCE_DAYS)
        take_target_step(f, walk, tf);
}

void GaussIntegrator::take_target_step(const DerivativeFunction& f,
                                       gauss::Walk& walk, double tf) {
    gauss::clip_to_end(walk, tf);
    const auto trial = gauss::try_step({f, stats_, settings_.tolerance},
                                       {walk.t, walk.y}, walk.h);
    if (!trial.is_converged) {
        if (std::abs(walk.h) <= settings_.min_step_days)
            throw_not_reached(walk.t, tf, "step below h_min");
        walk.h *= gauss::STEP_HALVING;
        stats_.num_rejected_steps++;
        return;
    }
    gauss::accept(walk, trial, stats_);
    const double h = gauss::iteration_scaled_step(walk.h, trial.iterations);
    walk.h = std::clamp(std::abs(h), settings_.min_step_days,
                        settings_.max_step_days) *
             walk.direction;
}

void GaussConfiguration::throw_not_reached(double t, double target,
                                           const char* reason) const {
    throw std::runtime_error(std::string("GaussIntegrator: ") + reason +
                             " at t = " + std::to_string(t) +
                             " before t = " + std::to_string(target));
}

}  // namespace astdyn::propagation
