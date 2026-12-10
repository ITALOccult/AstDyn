/**
 * @file RK4Integrator.cpp
 * @brief Classic fixed-step 4th order Runge-Kutta integrator.
 */
#include "astdyn/propagation/Integrator.hpp"

#include "ExplicitRungeKutta.hpp"
#include "astdyn/propagation/RKF78Coefficients.hpp"

#include <cmath>
#include <stdexcept>

namespace astdyn::propagation {

RK4Integrator::RK4Integrator(double step_size) : h_(step_size) {
    if (h_ <= 0.0) {
        throw std::invalid_argument("Step size must be positive");
    }
}

Eigen::VectorXd RK4Integrator::step(const DerivativeFunction& f, double t,
                                    const Eigen::VectorXd& y, double h) {
    const Eigen::VectorXd k1 = f(t, y);
    const Eigen::VectorXd k2 =
        f(t + rk4::HALF_STEP * h, y + rk4::HALF_STEP * h * k1);
    const Eigen::VectorXd k3 =
        f(t + rk4::HALF_STEP * h, y + rk4::HALF_STEP * h * k2);
    const Eigen::VectorXd k4 = f(t + h, y + h * k3);
    stats_.num_function_evals += RK4_EVALUATIONS_PER_STEP;
    return y + (h / rk4::WEIGHT_DIVISOR) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}

void RK4Integrator::advance(const DerivativeFunction& f,
                            explicit_rk::Walk& walk, double tf,
                            StepHistory* history) {
    const double h_dir = ((tf > walk.t) ? 1.0 : -1.0) * std::abs(h_);
    while (std::abs(tf - walk.t) > rk4::END_TOLERANCE_DAYS) {
        const double remaining = tf - walk.t;
        const double h =
            (std::abs(remaining) < std::abs(h_dir)) ? remaining : h_dir;
        walk.y = step(f, walk.t, walk.y, h);
        walk.t += h;
        stats_.num_steps++;
        explicit_rk::record(history, walk);
    }
}

Eigen::VectorXd RK4Integrator::integrate(const DerivativeFunction& f,
                                         const Eigen::VectorXd& y0, double t0,
                                         double tf) {
    stats_.reset();
    stats_.min_step_size = stats_.max_step_size = std::abs(h_);
    explicit_rk::Walk walk{t0, y0, h_, 0, 0};
    advance(f, walk, tf, nullptr);
    stats_.final_time = walk.t;
    return walk.y;
}

void RK4Integrator::integrate_steps(const DerivativeFunction& f,
                                    const Eigen::VectorXd& y0,
                                    IntegrationSpan span, StepHistory& out) {
    stats_.reset();
    out.t.clear();
    out.y.clear();
    stats_.min_step_size = stats_.max_step_size = std::abs(h_);
    explicit_rk::Walk walk{span.t0, y0, h_, 0, 0};
    explicit_rk::record(&out, walk);
    advance(f, walk, span.tf, &out);
    stats_.final_time = walk.t;
}

std::vector<Eigen::VectorXd> RK4Integrator::integrate_at(
    const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
    const std::vector<double>& t_targets) {
    stats_.reset();
    std::vector<Eigen::VectorXd> results;
    results.reserve(t_targets.size());
    explicit_rk::Walk walk{t0, y0, h_, 0, 0};
    for (double tf : t_targets) {
        advance(f, walk, tf, nullptr);
        results.push_back(walk.y);
    }
    stats_.final_time = walk.t;
    return results;
}

}  // namespace astdyn::propagation
