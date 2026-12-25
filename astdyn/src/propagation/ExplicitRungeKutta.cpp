/**
 * @file ExplicitRungeKutta.cpp
 * @brief Step control and dense output of the explicit Runge-Kutta
 *        integrators.
 */
#include "ExplicitRungeKutta.hpp"

#include "astdyn/propagation/RKF78Coefficients.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace astdyn::propagation::explicit_rk {

namespace {

/// Cubic Hermite basis: weights of the values (h0*) and slopes (h1*) at the
/// start (*0) and the end (*1) of a segment.
struct HermiteBasis {
    double h00, h10, h01, h11;
};

static HermiteBasis hermite_basis(double s) {
    const double s2 = s * s, s3 = s2 * s;
    return {2.0 * s3 - rkf78::HERMITE_THREE * s2 + 1.0, s3 - 2.0 * s2 + s,
            -2.0 * s3 + rkf78::HERMITE_THREE * s2, s3 - s2};
}

/// Cubic Hermite interpolation at t from the states and derivatives at
/// the two ends of a step; works for any state size (6, or 42 with STM).
Eigen::VectorXd hermite_interpolation(const Segment& sg, double t) {
    const double h = sg.tb - sg.ta;
    if (std::abs(h) < rkf78::MIN_SEGMENT_SPAN_DAYS) return sg.ya;
    const HermiteBasis b = hermite_basis((t - sg.ta) / h);
    return b.h00 * sg.ya + (b.h10 * h) * sg.dya + b.h01 * sg.yb +
           (b.h11 * h) * sg.dyb;
}

/// First segment that contains tf, within the margin; null if none.
const Segment* containing_segment(const std::vector<Segment>& segments,
                                  double tf) {
    for (const auto& sg : segments) {
        const double lo = std::min(sg.ta, sg.tb);
        const double hi = std::max(sg.ta, sg.tb);
        if (tf >= lo - rkf78::SEGMENT_MARGIN_DAYS &&
            tf <= hi + rkf78::SEGMENT_MARGIN_DAYS)
            return &sg;
    }
    return nullptr;
}

}  // namespace

void verify_iteration_limits(int count, int rejections) {
    if (count > rkf78::MAX_ITERATIONS)
        throw std::runtime_error("RKF78Integrator: Max iterations exceeded");
    if (rejections >= rkf78::MAX_CONSECUTIVE_REJECTIONS)
        throw std::runtime_error(
            "RKF78Integrator: Too many consecutive rejections");
}

double error_norm(const Eigen::VectorXd& y, const Eigen::VectorXd& y7,
                  const Eigen::VectorXd& y8) {
    double err = 0.0;
    for (int i = 0; i < y.size(); ++i) {
        const double scale =
            std::max({std::abs(y[i]), std::abs(y8[i]), 1.0});
        err = std::max(err, std::abs(y8[i] - y7[i]) / scale);
    }
    return err;
}

double scaled_step(double h_abs, double error_ratio) {
    return rkf78::STEP_SAFETY * h_abs *
           std::pow(error_ratio, rkf78::STEP_EXPONENT);
}

void record(StepHistory* history, const Walk& walk) {
    if (history == nullptr) return;
    history->t.push_back(walk.t);
    history->y.push_back(walk.y);
}

std::pair<double, double> target_range(double t0,
                                       const std::vector<double>& targets) {
    double t_min = t0, t_max = t0;
    for (double tf : targets) {
        t_min = std::min(t_min, tf);
        t_max = std::max(t_max, tf);
    }
    return {t_min, t_max};
}

Eigen::VectorXd dense_state(const std::vector<Segment>& segments, double tf,
                            const Start& start) {
    if (std::abs(tf - start.t0) < rkf78::END_TOLERANCE_DAYS)
        return start.y0;
    if (const Segment* found = containing_segment(segments, tf))
        return hermite_interpolation(*found, tf);
    if (segments.empty()) return start.y0;
    // A target just past the numerical edge takes the nearest end.
    const auto& sg = segments.back();
    return (std::abs(tf - sg.tb) < std::abs(tf - sg.ta)) ? sg.yb : sg.ya;
}

}  // namespace astdyn::propagation::explicit_rk
