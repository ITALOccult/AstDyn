/**
 * @file RKF78Integrator.cpp
 * @brief Runge-Kutta-Fehlberg 7(8) adaptive integrator.
 */
#include "astdyn/propagation/Integrator.hpp"

#include "ExplicitRungeKutta.hpp"
#include "astdyn/propagation/RKF78Coefficients.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <span>

namespace astdyn::propagation {

RKF78Configuration::RKF78Configuration(double initial_step, double tolerance,
                                       double min_step, double max_step)
    : h_initial_(initial_step),
      tolerance_(tolerance),
      h_min_(min_step),
      h_max_(max_step) {
    if (h_initial_ <= 0.0) {
        throw std::invalid_argument("Initial step size must be positive");
    }
    if (tolerance_ <= 0.0) {
        throw std::invalid_argument("Tolerance must be positive");
    }
}

namespace {

/// @p y plus @p h times the slopes @p k with the first weights @p weights.
static Eigen::VectorXd combined(Eigen::VectorXd y, double h,
                                const std::vector<Eigen::VectorXd>& k,
                                std::span<const double> weights) {
    for (std::size_t i = 0; i < weights.size(); ++i) y += h * weights[i] * k[i];
    return y;
}

}  // namespace

std::vector<Eigen::VectorXd> RKF78Stepper::stages(const DerivativeFunction& f,
                                                  double t,
                                                  const Eigen::VectorXd& y,
                                                  double h) {
    std::vector<Eigen::VectorXd> k(rkf78::STAGES);
    k[0] = f(t, y);
    stats_.num_function_evals++;
    for (int i = 1; i < rkf78::STAGES; ++i) {
        k[i] = f(t + rkf78::C[i] * h,
                 combined(y, h, k, std::span(rkf78::A[i]).first(i)));
        stats_.num_function_evals++;
    }
    return k;
}

explicit_rk::EmbeddedStep RKF78Stepper::embedded_pair(
    const DerivativeFunction& f, double t, const Eigen::VectorXd& y, double h) {
    const std::vector<Eigen::VectorXd> k = stages(f, t, y, h);
    const Eigen::VectorXd y7 = combined(y, h, k, rkf78::B7);
    const Eigen::VectorXd y8 = combined(y, h, k, rkf78::B8);
    return {y8, explicit_rk::error_norm(y, y7, y8)};
}

bool RKF78Stepper::adaptive_step(const DerivativeFunction& f, double& t,
                                 Eigen::VectorXd& y, double& h) {
    const explicit_rk::EmbeddedStep trial = embedded_pair(f, t, y, h);
    // At the minimum step the error is accepted: rejecting forever at the
    // same step would deadlock.
    if (trial.rel_err > tolerance_ && std::abs(h) > h_min_) {
        h = rejected_step(h, trial.rel_err);
        return false;
    }
    y = trial.y8;
    t += h;
    h = accepted_step(h, trial.rel_err);
    return true;
}

double RKF78Stepper::rejected_step(double h, double rel_err) {
    stats_.num_rejected_steps++;
    const double dir = (h >= 0.0) ? 1.0 : -1.0;
    return dir * std::max(h_min_, explicit_rk::scaled_step(
                                      std::abs(h), tolerance_ / rel_err));
}

double RKF78Stepper::accepted_step(double h, double rel_err) {
    stats_.num_steps++;
    stats_.min_step_size = std::min(stats_.min_step_size, std::abs(h));
    stats_.max_step_size = std::max(stats_.max_step_size, std::abs(h));
    const double dir = (h >= 0.0) ? 1.0 : -1.0;
    const double ratio = tolerance_ / std::max(rel_err, rkf78::MIN_ERROR);
    return dir * std::clamp(explicit_rk::scaled_step(std::abs(h), ratio),
                            h_min_, h_max_);
}

void RKF78Integrator::advance(const DerivativeFunction& f,
                              explicit_rk::Walk& walk, double tf,
                              StepHistory* history) {
    while (std::abs(tf - walk.t) > rkf78::END_TOLERANCE_DAYS) {
        explicit_rk::verify_iteration_limits(++walk.iterations,
                                             walk.rejections);
        double step_h =
            (std::abs(tf - walk.t) < std::abs(walk.h)) ? (tf - walk.t)
                                                       : walk.h;
        const bool is_accepted = adaptive_step(f, walk.t, walk.y, step_h);
        walk.h = step_h;
        walk.rejections = is_accepted ? 0 : walk.rejections + 1;
        if (is_accepted) explicit_rk::record(history, walk);
    }
}

Eigen::VectorXd RKF78Integrator::integrate(const DerivativeFunction& f,
                                           const Eigen::VectorXd& y0, double t0,
                                           double tf) {
    stats_.reset();
    const double h = ((tf > t0) ? 1.0 : -1.0) * std::abs(h_initial_);
    explicit_rk::Walk walk{t0, y0, h, 0, 0};
    advance(f, walk, tf, nullptr);
    stats_.final_time = walk.t;
    return walk.y;
}

void RKF78Integrator::integrate_steps(const DerivativeFunction& f,
                                      const Eigen::VectorXd& y0,
                                      IntegrationSpan span, StepHistory& out) {
    stats_.reset();
    stats_.min_step_size = std::abs(h_initial_);
    stats_.max_step_size = std::abs(h_initial_);
    out.t.clear();
    out.y.clear();
    const double h =
        ((span.tf > span.t0) ? 1.0 : -1.0) * std::abs(h_initial_);
    explicit_rk::Walk walk{span.t0, y0, h, 0, 0};
    explicit_rk::record(&out, walk);
    advance(f, walk, span.tf, &out);
    stats_.final_time = walk.t;
}

}  // namespace astdyn::propagation
