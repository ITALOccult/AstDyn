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
#include "astdyn/core/Constants.hpp"
#include <cmath>
#include <stdexcept>
#include <string>

namespace astdyn::propagation {

using namespace astdyn::constants;

namespace {
// Laskar & Robutel (2001), SABA4: c1 c2 c3 c2 c1 drifts, d1 d2 d2 d1 kicks.
const double SQRT30 = std::sqrt(30.0);
const double C1 = 0.5 - std::sqrt(525.0 + 70.0 * SQRT30) / 70.0;
const double C2 =
    (std::sqrt(525.0 + 70.0 * SQRT30) - std::sqrt(525.0 - 70.0 * SQRT30)) /
    70.0;
const double C3 = std::sqrt(525.0 - 70.0 * SQRT30) / 35.0;
const double D1 = 0.25 - SQRT30 / 72.0;
const double D2 = 0.25 + SQRT30 / 72.0;
// SABA2 (error estimate): c1 c2 c1 drifts, 1/2 1/2 kicks.
const double S2_C1 = 0.5 - std::sqrt(3.0) / 6.0;
const double S2_C2 = std::sqrt(3.0) / 3.0;
constexpr int MAX_STEPS = 5'000'000;
}  // namespace

const double SABA4Integrator::c_coeffs_[num_c_] = {C1, C2, C3, 0.0};
const double SABA4Integrator::d_coeffs_[num_d_] = {D1, D2, D2, D1};

SABA4Integrator::SABA4Integrator(double initial_step, double tolerance,
                                 double min_step, double max_step)
    : h_initial_(initial_step),
      tolerance_(tolerance),
      h_min_(min_step),
      h_max_(max_step) {}

void SABA4Integrator::split_state(const Eigen::VectorXd& y, Eigen::VectorXd& q,
                                  Eigen::VectorXd& p) const {
    if (y.size() != 6) {
        throw std::invalid_argument(
            "SABA4Integrator: only the 6-component state of one body is "
            "supported "
            "(got " +
            std::to_string(y.size()) + " components)");
    }
    q = y.head<3>();
    p = y.tail<3>();
}

Eigen::VectorXd SABA4Integrator::join_state(const Eigen::VectorXd& q,
                                            const Eigen::VectorXd& p) const {
    Eigen::VectorXd y(6);
    y << q, p;
    return y;
}

Eigen::VectorXd SABA4Integrator::compute_force(const DerivativeFunction& f,
                                               double t,
                                               const Eigen::VectorXd& q,
                                               const Eigen::VectorXd& p) const {
    return f(t, join_state(q, p)).tail(3);
}

Eigen::VectorXd SABA4Integrator::perturbing_force(
    const DerivativeFunction& f, double t, const Eigen::VectorXd& q,
    const Eigen::VectorXd& p) const {
    const double r = q.norm();
    return compute_force(f, t, q, p) + (GMS / (r * r * r)) * q;
}

// Gauss f and g functions with the eccentric-anomaly increment dE, solved by
// Newton from n dt = dE - (1 - r0/a) sin dE + sigma0/sqrt(a) (1 - cos dE).
void SABA4Integrator::kepler_drift(Eigen::VectorXd& q, Eigen::VectorXd& p,
                                   double dt) const {
    const double r0 = q.norm();
    const double v2 = p.squaredNorm();
    const double inv_a = 2.0 / r0 - v2 / GMS;
    if (inv_a <= 0.0) {
        throw std::runtime_error(
            "SABA4Integrator: Keplerian drift needs a bound orbit (energy >= "
            "0)");
    }
    const double a = 1.0 / inv_a;
    const double sqrt_a = std::sqrt(a);
    const double n = std::sqrt(GMS * inv_a * inv_a * inv_a);
    const double sigma0 = q.dot(p) / std::sqrt(GMS);
    const double ec = 1.0 - r0 * inv_a;  // e cos E0
    const double es = sigma0 / sqrt_a;   // e sin E0
    const double mean = n * dt;
    double dE = mean;
    for (int iter = 0; iter < 50; ++iter) {
        const double s = std::sin(dE), c = std::cos(dE);
        const double g = dE - ec * s + es * (1.0 - c) - mean;
        const double step = g / (1.0 - ec * c + es * s);
        dE -= step;
        if (std::abs(step) < 1e-15 * std::max(1.0, std::abs(dE))) break;
    }
    const double s = std::sin(dE), c = std::cos(dE);
    const double fg_f = 1.0 - a / r0 * (1.0 - c);
    const double fg_g = dt + (s - dE) / n;
    const Eigen::Vector3d q_new = fg_f * q + fg_g * p;
    const double r = q_new.norm();
    const double fdot = -std::sqrt(GMS * a) * s / (r * r0);
    const double gdot = 1.0 - a / r * (1.0 - c);
    p = fdot * q + gdot * p;
    q = q_new;
}

Eigen::VectorXd SABA4Integrator::saba2_step(const DerivativeFunction& f,
                                            const Eigen::VectorXd& y, double t,
                                            double h) {
    Eigen::VectorXd q, p;
    split_state(y, q, p);
    double tau = t;
    auto drift = [&](double c) {
        kepler_drift(q, p, c * h);
        tau += c * h;
    };
    auto kick = [&](double d) {
        p += d * h * perturbing_force(f, tau, q, p);
        stats_.num_function_evals++;
    };
    drift(S2_C1);
    kick(0.5);
    drift(S2_C2);
    kick(0.5);
    drift(S2_C1);
    return join_state(q, p);
}

Eigen::VectorXd SABA4Integrator::saba4_step(const DerivativeFunction& f,
                                            const Eigen::VectorXd& y, double t,
                                            double h) {
    Eigen::VectorXd q, p;
    split_state(y, q, p);
    double tau = t;
    auto drift = [&](double c) {
        kepler_drift(q, p, c * h);
        tau += c * h;
    };
    auto kick = [&](double d) {
        p += d * h * perturbing_force(f, tau, q, p);
        stats_.num_function_evals++;
    };
    drift(C1);
    kick(D1);
    drift(C2);
    kick(D2);
    drift(C3);
    kick(D2);
    drift(C2);
    kick(D1);
    drift(C1);
    return join_state(q, p);
}

double SABA4Integrator::adapt_step_size(double h_current, double error_estimate,
                                        bool) {
    // The SABA2 - SABA4 difference is O(eps h^4): exponent 1/4.
    double scale =
        0.9 * std::pow(tolerance_ / std::max(error_estimate, 1e-30), 0.25);
    scale = std::max(0.2, std::min(5.0, scale));
    const double h_new = std::abs(h_current) * scale;
    return std::copysign(std::max(h_min_, std::min(h_max_, h_new)), h_current);
}

double SABA4Integrator::compute_energy(const Eigen::VectorXd& y) const {
    if (y.size() != 6) return 0.0;
    const double r = y.head<3>().norm();
    return r < 1e-10 ? 0.0 : 0.5 * y.tail<3>().squaredNorm() - GMS / r;
}

// One accepted step towards target (rejected steps are retried with a smaller
// h).
Eigen::VectorXd SABA4Integrator::advance(const DerivativeFunction& f,
                                         const Eigen::VectorXd& y, double& t,
                                         double& h, double target) {
    while (true) {
        if (stats_.num_steps + stats_.num_rejected_steps >= MAX_STEPS) {
            throw std::runtime_error(
                "SABA4Integrator: step limit reached at t = " +
                std::to_string(t) + " before t = " + std::to_string(target));
        }
        const double current_h =
            (std::abs(target - t) < std::abs(h)) ? (target - t) : h;
        const Eigen::VectorXd y4 = saba4_step(f, y, t, current_h);
        const Eigen::VectorXd y2 = saba2_step(f, y, t, current_h);
        const double err = (y4 - y2).norm();
        if (y4.allFinite() &&
            (err <= tolerance_ || std::abs(current_h) <= h_min_)) {
            t += current_h;
            stats_.num_steps++;
            if (std::abs(current_h) == std::abs(h))
                h = adapt_step_size(current_h, err, true);
            return y4;
        }
        stats_.num_rejected_steps++;
        h = adapt_step_size(current_h, err, false);
    }
}

Eigen::VectorXd SABA4Integrator::integrate(const DerivativeFunction& f,
                                           const Eigen::VectorXd& y0, double t0,
                                           double tf) {
    Integrator::reset_statistics();
    double t = t0, h = ((tf > t0) ? 1.0 : -1.0) * std::abs(h_initial_);
    Eigen::VectorXd y = y0;
    initial_energy_ = compute_energy(y0);
    while (std::abs(tf - t) > 1e-14) y = advance(f, y, t, h, tf);
    stats_.final_time = t;
    return y;
}

void SABA4Integrator::integrate_steps(const DerivativeFunction& f,
                                      const Eigen::VectorXd& y0, double t0,
                                      double tf, std::vector<double>& t_out,
                                      std::vector<Eigen::VectorXd>& y_out) {
    Integrator::reset_statistics();
    double t = t0, h = ((tf > t0) ? 1.0 : -1.0) * std::abs(h_initial_);
    Eigen::VectorXd y = y0;
    t_out = {t};
    y_out = {y};
    while (std::abs(tf - t) > 1e-14) {
        y = advance(f, y, t, h, tf);
        t_out.push_back(t);
        y_out.push_back(y);
    }
    stats_.final_time = t;
}

std::vector<Eigen::VectorXd> SABA4Integrator::integrate_at(
    const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
    const std::vector<double>& t_targets) {
    Integrator::reset_statistics();
    std::vector<Eigen::VectorXd> res;
    res.reserve(t_targets.size());
    double t = t0, h = std::abs(h_initial_);
    Eigen::VectorXd y = y0;
    initial_energy_ = compute_energy(y0);
    for (double tf : t_targets) {
        h = ((tf >= t) ? 1.0 : -1.0) * std::abs(h);
        while (std::abs(tf - t) > 1e-14) y = advance(f, y, t, h, tf);
        res.push_back(y);
    }
    stats_.final_time = t;
    return res;
}

}  // namespace astdyn::propagation
