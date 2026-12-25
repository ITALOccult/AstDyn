/**
 * @file saba4_integrator.cpp
 * @brief SABA4 (Laskar & Robutel 2001) with a Keplerian drift and adaptive
 * step.
 *
 * Rewritten on 2026-12-05. The previous version used a free-particle drift and
 * coefficients that are not those of SABA4 (c = 0.161, 0.339, 0, ...): its
 * measured order on a two-body orbit was 2.0. With the Keplerian drift the
 * two-body problem is integrated exactly and the error comes only from the
 * perturbations, O(eps h^8 + eps^2 h^2).
 */

#include "astdyn/propagation/saba4_integrator.hpp"

#include "SABA4Kepler.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/propagation/SABA4Coefficients.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace astdyn::propagation {

using astdyn::constants::GMS;

namespace {
const saba4::SplittingScheme SABA4_SCHEME{saba4::SABA4_DRIFTS,
                                          saba4::SABA4_KICKS};
const saba4::SplittingScheme SABA2_SCHEME{saba4::SABA2_DRIFTS,
                                          saba4::SABA2_KICKS};
}  // namespace

SABA4Steps::SABA4Steps(double initial_step, double tolerance, double min_step,
                       double max_step)
    : h_initial_(initial_step),
      tolerance_(tolerance),
      h_min_(min_step),
      h_max_(max_step) {}

Eigen::VectorXd SABA4Steps::perturbing_force(const DerivativeFunction& f,
                                             const saba4::Phase& phase) {
    const double r = phase.q.norm();
    const Eigen::VectorXd force =
        f(phase.tau, saba4::state_of(phase)).tail(SPACE_DIMENSIONS);
    return force + (GMS / (r * r * r)) * phase.q;
}

Eigen::VectorXd SABA4Steps::split_step(const DerivativeFunction& f,
                                       const Eigen::VectorXd& y,
                                       saba4::StepStart start,
                                       const saba4::SplittingScheme& scheme) {
    saba4::Phase phase = saba4::phase_of(y, start.t);
    auto drift = [&](double c) {
        saba4::kepler_drift(phase.q, phase.p, c * start.h);
        phase.tau += c * start.h;
    };
    drift(scheme.drifts[0]);
    for (size_t i = 0; i < scheme.kicks.size(); ++i) {
        phase.p += scheme.kicks[i] * start.h * perturbing_force(f, phase);
        stats_.num_function_evals++;
        drift(scheme.drifts[i + 1]);
    }
    return saba4::state_of(phase);
}

double SABA4Steps::adapt_step_size(double h_current,
                                   double error_estimate) const {
    double scale =
        saba4::STEP_SAFETY *
        std::pow(tolerance_ / std::max(error_estimate, saba4::MIN_ERROR),
                 saba4::STEP_EXPONENT);
    scale = std::max(saba4::MIN_STEP_SCALE,
                     std::min(saba4::MAX_STEP_SCALE, scale));
    const double h_new = std::abs(h_current) * scale;
    return std::copysign(std::max(h_min_, std::min(h_max_, h_new)), h_current);
}

void SABA4Steps::check_step_limit(double t, double target) const {
    if (stats_.num_steps + stats_.num_rejected_steps >= saba4::MAX_STEPS) {
        throw std::runtime_error(
            "SABA4Integrator: step limit reached at t = " + std::to_string(t) +
            " before t = " + std::to_string(target));
    }
}

bool SABA4Steps::is_acceptable(const Eigen::VectorXd& y4, double err,
                               double h) const {
    return y4.allFinite() && (err <= tolerance_ || std::abs(h) <= h_min_);
}

// One accepted step towards target (rejected steps are retried with a
// smaller h); the step grows only after a full, untruncated step.
Eigen::VectorXd SABA4Integrator::advance(const DerivativeFunction& f,
                                         const Eigen::VectorXd& y,
                                         saba4::StepStart& walk,
                                         double target) {
    while (true) {
        check_step_limit(walk.t, target);
        const saba4::StepStart start{
            walk.t, (std::abs(target - walk.t) < std::abs(walk.h))
                        ? (target - walk.t)
                        : walk.h};
        const Eigen::VectorXd y4 = split_step(f, y, start, SABA4_SCHEME);
        const double err = (y4 - split_step(f, y, start, SABA2_SCHEME)).norm();
        if (is_acceptable(y4, err, start.h)) {
            accept_step(walk, start.h, err);
            return y4;
        }
        stats_.num_rejected_steps++;
        walk.h = adapt_step_size(start.h, err);
    }
}

void SABA4Steps::accept_step(saba4::StepStart& walk, double h, double err) {
    stats_.num_steps++;
    if (std::abs(h) == std::abs(walk.h)) walk.h = adapt_step_size(h, err);
    walk.t += h;
}

Eigen::VectorXd SABA4Integrator::integrate(const DerivativeFunction& f,
                                           const Eigen::VectorXd& y0, double t0,
                                           double tf) {
    Integrator::reset_statistics();
    saba4::StepStart walk{t0, ((tf > t0) ? 1.0 : -1.0) * std::abs(h_initial_)};
    Eigen::VectorXd y = y0;
    while (std::abs(tf - walk.t) > saba4::END_TOLERANCE_DAYS)
        y = advance(f, y, walk, tf);
    stats_.final_time = walk.t;
    return y;
}

void SABA4Integrator::integrate_steps(const DerivativeFunction& f,
                                      const Eigen::VectorXd& y0,
                                      IntegrationSpan span, StepHistory& out) {
    Integrator::reset_statistics();
    const double dir = (span.tf > span.t0) ? 1.0 : -1.0;
    saba4::StepStart walk{span.t0, dir * std::abs(h_initial_)};
    Eigen::VectorXd y = y0;
    out.t = {walk.t};
    out.y = {y};
    while (std::abs(span.tf - walk.t) > saba4::END_TOLERANCE_DAYS) {
        y = advance(f, y, walk, span.tf);
        out.t.push_back(walk.t);
        out.y.push_back(y);
    }
    stats_.final_time = walk.t;
}

std::vector<Eigen::VectorXd> SABA4Integrator::integrate_at(
    const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
    const std::vector<double>& t_targets) {
    Integrator::reset_statistics();
    std::vector<Eigen::VectorXd> res;
    res.reserve(t_targets.size());
    saba4::StepStart walk{t0, std::abs(h_initial_)};
    for (double tf : t_targets) {
        // Each target starts from the state at the one before.
        res.push_back(res.empty() ? y0 : res.back());
        walk.h = ((tf >= walk.t) ? 1.0 : -1.0) * std::abs(walk.h);
        while (std::abs(tf - walk.t) > saba4::END_TOLERANCE_DAYS)
            res.back() = advance(f, res.back(), walk, tf);
    }
    stats_.final_time = walk.t;
    return res;
}

}  // namespace astdyn::propagation
