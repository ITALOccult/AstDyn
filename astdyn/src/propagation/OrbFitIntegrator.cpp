#include <string>
#include <stdexcept>
#include "astdyn/propagation/OrbFitIntegrator.hpp"
#include <cmath>
#include <algorithm>

namespace astdyn::propagation {

namespace {

using namespace orbfit;  // Dormand-Prince tableau and controller

/// Start of an attempted step: state, time and step size.
struct StepPoint {
    const Eigen::VectorXd& y;
    double t;
    double h;
};

/// The first four slopes of one Dormand-Prince step.
struct DpFirstSlopes {
    Eigen::VectorXd k1, k2, k3, k4;
};

/// The seven slopes of one Dormand-Prince step and its 5th-order result.
struct DpTrial : DpFirstSlopes {
    Eigen::VectorXd k5, k6, k7;
    Eigen::VectorXd y5;
};

void first_slopes(DpTrial& k, const DerivativeFunction& f, StepPoint p) {
    const auto& [y, t, h] = p;
    k.k1 = f(t, y);
    k.k2 = f(t + h * DP_C2, y + h * DP_A21 * k.k1);
    k.k3 = f(t + h * DP_C3, y + h * (DP_A31 * k.k1 + DP_A32 * k.k2));
    k.k4 = f(t + h * DP_C4,
             y + h * (DP_A41 * k.k1 + DP_A42 * k.k2 + DP_A43 * k.k3));
}

void last_slopes(DpTrial& k, const DerivativeFunction& f, StepPoint p) {
    const auto& [y, t, h] = p;
    k.k5 = f(t + h, y + h * (DP_A51 * k.k1 + DP_A52 * k.k2 +
                             DP_A53 * k.k3 + DP_A54 * k.k4));
    k.k6 = f(t + h, y + h * (DP_A61 * k.k1 + DP_A62 * k.k2 +
                             DP_A63 * k.k3 + DP_A64 * k.k4 +
                             DP_A65 * k.k5));
}

DpTrial dp_trial(const DerivativeFunction& f, StepPoint p) {
    DpTrial k;
    first_slopes(k, f, p);
    last_slopes(k, f, p);
    k.y5 = p.y + p.h * (DP_B1 * k.k1 + DP_B3 * k.k3 + DP_B4 * k.k4 +
                        DP_B5 * k.k5 + DP_B6 * k.k6);
    k.k7 = f(p.t + p.h, k.y5);
    return k;
}

/// Difference of the 5th- and 4th-order solutions, component @p i.
double error_estimate(const DpTrial& k, size_t i, double h) {
    return h * (DP_E1 * k.k1[i] + DP_E3 * k.k3[i] + DP_E4 * k.k4[i] +
                DP_E5 * k.k5[i] + DP_E6 * k.k6[i] + DP_E7 * k.k7[i]);
}

/// RMS error scaled by atol + tol |y| (accept when <= 1).
double error_norm(const DpTrial& k, StepPoint p, double tol) {
    double err = 0.0;
    for (size_t i = 0; i < static_cast<size_t>(p.y.size()); i++) {
        const double ei = error_estimate(k, i, p.h);
        const double sc = DEFAULT_ABSOLUTE_TOLERANCE +
                          tol * std::max(std::abs(p.y[i]), std::abs(k.y5[i]));
        err += (ei / sc) * (ei / sc);
    }
    return std::sqrt(err / p.y.size());
}

/// +1 when integrating forward to @p tf, -1 otherwise.
double direction(double t, double tf) { return (tf > t) ? 1.0 : -1.0; }

/// @p h shortened so as not to overshoot @p tf from @p t.
double clipped_step(double h, double t, double tf) {
    return (std::abs(h) > std::abs(tf - t)) ? tf - t : h;
}

}  // namespace

// ---- OrbFitIntegratorBase -----------------------------------------------

Eigen::VectorXd OrbFitIntegratorBase::integrate(const DerivativeFunction& f,
                                                const Eigen::VectorXd& y0,
                                                double t0, double tf) {
    StepHistory steps;
    integrate_steps(f, y0, {t0, tf}, steps);
    return steps.y.back();
}

std::vector<Eigen::VectorXd> OrbFitIntegratorBase::integrate_at(
    const DerivativeFunction& f, const Eigen::VectorXd& y0, double t,
    const std::vector<double>& t_targets) {
    std::vector<Eigen::VectorXd> results;
    results.reserve(t_targets.size());
    Eigen::VectorXd y = y0;
    for (double target_time : t_targets) {
        if (!(std::abs(target_time - t) < ORBFIT_SAME_TIME_DAYS)) {
            y = integrate(f, y, t, target_time);
            t = target_time;
        }
        results.push_back(y);
    }
    return results;
}

void OrbFitIntegratorBase::record_accepted_step(double h) {
    stats_.num_steps++;
    stats_.min_step_size = (stats_.min_step_size == 0.0)
                               ? std::abs(h)
                               : std::min(stats_.min_step_size, std::abs(h));
    stats_.max_step_size = std::max(stats_.max_step_size, std::abs(h));
}

void OrbFitIntegratorBase::require_reached(double t, double tf, double sign) {
    // The step limit used to end the loop in silence, short of tf.
    if (sign * (tf - t) > ORBFIT_END_TOLERANCE_DAYS) {
        throw std::runtime_error(
            "OrbFit integrator: step limit reached at t = " +
            std::to_string(t) + " before t = " + std::to_string(tf));
    }
}

// ---- OrbFitDPIntegrator -------------------------------------------------

struct OrbFitDPIntegrator::Cursor {
    Eigen::VectorXd y;
    double t;
    double h;
    double sign;
};

OrbFitDPIntegrator::Cursor OrbFitDPIntegrator::attempt_step(
    const DerivativeFunction& f, Cursor c, StepHistory& out) {
    const StepPoint p{c.y, c.t, c.h};
    const DpTrial k = dp_trial(f, p);
    const double err = error_norm(k, p, tol_);
    stats_.num_function_evals += DP_EVALUATIONS_PER_STEP;
    if (err <= 1.0) {
        c.t += c.h;
        c.y = k.y5;
        out.t.push_back(c.t);
        out.y.push_back(c.y);
        record_accepted_step(c.h);
    } else {
        stats_.num_rejected_steps++;
    }
    c.h = dp_next_step(c.h, err, c.sign, {h_min_, h_max_});
    return c;
}

void OrbFitDPIntegrator::integrate_steps(const DerivativeFunction& f,
                                         const Eigen::VectorXd& y0,
                                         IntegrationSpan span,
                                         StepHistory& out) {
    stats_.reset();
    const double sign = direction(span.t0, span.tf);
    Cursor c{y0, span.t0, sign > 0 ? h_init_ : -h_init_, sign};
    out.t.push_back(c.t);
    out.y.push_back(c.y);
    for (int step = 0; step < ORBFIT_MAX_STEPS; step++) {
        if (sign * (span.tf - c.t) <= 0.0) break;
        c.h = clipped_step(c.h, c.t, span.tf);
        c = attempt_step(f, c, out);
    }
    stats_.final_time = c.t;
    require_reached(c.t, span.tf, sign);
}

// ---- OrbFitRK4Integrator ------------------------------------------------

namespace {

/// Where the fixed-step integration is, and its next step.
struct Rk4Walk {
    Eigen::VectorXd y;
    double t;
    double h;
};

/// State after one RK4 step of size @p h from @p y at @p t.
Eigen::VectorXd rk4_advance(const DerivativeFunction& f, StepPoint p) {
    const Eigen::VectorXd k1 = f(p.t, p.y);
    const Eigen::VectorXd k2 = f(p.t + p.h / 2.0, p.y + p.h * k1 / 2.0);
    const Eigen::VectorXd k3 = f(p.t + p.h / 2.0, p.y + p.h * k2 / 2.0);
    const Eigen::VectorXd k4 = f(p.t + p.h, p.y + p.h * k3);
    return p.y + (p.h / RK4_DENOMINATOR) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}

}  // namespace

void OrbFitRK4Integrator::integrate_steps(const DerivativeFunction& f,
                                          const Eigen::VectorXd& y0,
                                          IntegrationSpan span,
                                          StepHistory& out) {
    stats_.reset();
    const double sign = direction(span.t0, span.tf);
    Rk4Walk c{y0, span.t0, sign * std::abs(h_)};
    out.t.push_back(c.t);
    out.y.push_back(c.y);
    for (int step = 0; step < ORBFIT_MAX_STEPS; step++) {
        if (sign * (span.tf - c.t) <= 0.0) break;
        c.h = clipped_step(c.h, c.t, span.tf);
        c.y = rk4_advance(f, {c.y, c.t, c.h});
        c.t += c.h;
        stats_.num_function_evals += RK4_EVALUATIONS_PER_STEP;
        record_accepted_step(c.h);
        out.t.push_back(c.t);
        out.y.push_back(c.y);
    }
    stats_.final_time = c.t;
    require_reached(c.t, span.tf, sign);
}

}  // namespace astdyn::propagation
