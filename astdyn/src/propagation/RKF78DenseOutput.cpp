/**
 * @file RKF78DenseOutput.cpp
 * @brief States of RKF78Integrator at arbitrary times, by cubic Hermite
 *        interpolation within the accepted steps.
 */
#include "astdyn/propagation/Integrator.hpp"

#include "ExplicitRungeKutta.hpp"
#include "astdyn/propagation/RKF78Coefficients.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::propagation {

std::vector<Eigen::VectorXd> RKF78Integrator::integrate_at(
    const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
    const std::vector<double>& t_targets) {
    stats_.reset();
    std::vector<Eigen::VectorXd> results(t_targets.size());
    if (t_targets.empty()) return results;
    // Targets may lie on both sides of t0 and in any order: integrate
    // backward and forward to cover them all, then interpolate.
    const auto [t_min, t_max] = explicit_rk::target_range(t0, t_targets);
    const explicit_rk::Start start{t0, y0};
    std::vector<explicit_rk::Segment> segments;
    collect_segments(f, start, t_min, segments);
    collect_segments(f, start, t_max, segments);
    for (size_t i = 0; i < t_targets.size(); ++i)
        results[i] = explicit_rk::dense_state(segments, t_targets[i], start);
    stats_.final_time = t_max;
    return results;
}

void RKF78Integrator::collect_segments(
    const DerivativeFunction& f, const explicit_rk::Start& start,
    double t_end, std::vector<explicit_rk::Segment>& segments) {
    if (std::abs(t_end - start.t0) < rkf78::END_TOLERANCE_DAYS) return;
    const double dir = (t_end > start.t0) ? 1.0 : -1.0;
    // Here walk.h is the magnitude of the working step.
    explicit_rk::Walk walk{start.t0, start.y0, std::abs(h_initial_), 0, 0};
    while (dir * (t_end - walk.t) > rkf78::END_TOLERANCE_DAYS) {
        // Steps are capped: the Hermite interpolation errs as O(h^4).
        double h = dir * std::min(walk.h, rkf78::DENSE_MAX_STEP_DAYS);
        if (dir * ((walk.t + h) - t_end) > 0.0) h = t_end - walk.t;
        explicit_rk::verify_iteration_limits(++walk.iterations,
                                             walk.rejections);
        try_dense_step(f, walk, h, segments);
    }
}

void RKF78Integrator::try_dense_step(
    const DerivativeFunction& f, explicit_rk::Walk& walk, double h,
    std::vector<explicit_rk::Segment>& segments) {
    const double t_a = walk.t;
    const Eigen::VectorXd y_a = walk.y;
    const Eigen::VectorXd dy_a = f(t_a, y_a);
    const bool is_accepted = adaptive_step(f, walk.t, walk.y, h);
    if (is_accepted) {
        const Eigen::VectorXd dy_b = f(walk.t, walk.y);
        segments.push_back({t_a, walk.t, y_a, dy_a, walk.y, dy_b});
    }
    walk.rejections = is_accepted ? 0 : walk.rejections + 1;
    walk.h = std::abs(h);
}

}  // namespace astdyn::propagation
