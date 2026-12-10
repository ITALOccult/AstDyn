/**
 * @file AASIntegrator.cpp
 * @brief AAS Adaptive Symplectic Integrator Implementation (Time-Transformed)
 */

#include <stdexcept>
#include "astdyn/propagation/AASIntegrator.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/utils/Atomics.hpp"
#include <cmath>
#include <cstdlib>
#include <iostream>

namespace astdyn::propagation {

namespace {
constexpr int MAX_INTEGRATION_STEPS = 20'000'000;
constexpr double MIN_STEP_SIZE_DAYS = 1e-8;
constexpr double MAX_STEP_SIZE_DAYS = 100.0;
constexpr double MIN_GRADIENT_FLOOR = 1e-20;
constexpr double MIN_RADIUS_AU = 1e-6;
constexpr double PERIHELION_RADIUS_AU = 2.0 * constants::R_SUN_AU;
constexpr double PERIHELION_MAX_STEP_DAYS =
    60.0 / constants::SECONDS_PER_DAY;          // 1 minute
constexpr double PERIOD_FRACTION_LIMIT = 20.0;  // max step = T_local / 20
}  // namespace

AASIntegrator::AASIntegrator(double precision, std::vector<double> gms,
                             double j2, double r_eq, int order)
    : precision_(precision),
      gms_(gms),
      n_bodies_(gms.size()),
      j2_(j2),
      r_eq_(r_eq) {
    if (order != 4 && order != 6)
        throw std::invalid_argument("AASIntegrator: order must be 4 or 6");
    order_ = order;
    const double k = std::pow(2.0, 1.0 / 3.0);
    w1 = 1.0 / (2.0 - k);
    w0 = 1.0 - 2.0 * w1;
    d1 = w1;
    d2 = w0;
    c1 = w1 / 2.0;
    c2 = (w1 + w0) / 2.0;
}

void AASIntegrator::set_central_body(double mu, double J2, double R_eq) {
    if (gms_.empty())
        gms_.push_back(mu);
    else
        gms_[0] = mu;
    j2_ = J2;
    r_eq_ = R_eq;
}

void AASIntegrator::split_state(const Eigen::VectorXd& y, Eigen::VectorXd& q,
                                Eigen::VectorXd& p) const {
    const size_t n = n_bodies_ * 3;
    q.resize(n);
    p.resize(n);
    for (size_t i = 0; i < n_bodies_; ++i) {
        q.segment<3>(i * 3) = y.segment<3>(i * 6);
        p.segment<3>(i * 3) = y.segment<3>(i * 6 + 3);
    }
}

Eigen::VectorXd AASIntegrator::join_state(const Eigen::VectorXd& q,
                                          const Eigen::VectorXd& p) const {
    Eigen::VectorXd y(n_bodies_ * 6);
    for (size_t i = 0; i < n_bodies_; ++i) {
        y.segment<3>(i * 6) = q.segment<3>(i * 3);
        y.segment<3>(i * 6 + 3) = p.segment<3>(i * 3);
    }
    return y;
}

Eigen::MatrixXd AASIntegrator::init_phi_from_state(
    const Eigen::VectorXd& y0) const {
    const size_t n6 = n_bodies_ * 6;
    const Eigen::Index phi_size = static_cast<Eigen::Index>(n6 + n6 * n6);
    if (y0.size() != phi_size) return {};
    Eigen::MatrixXd phi(n6, n6);
    for (size_t i = 0; i < n6 * n6; ++i)
        phi(i / n6, i % n6) = y0[static_cast<Eigen::Index>(n6 + i)];
    return phi;
}

double AASIntegrator::compute_force_gradient(const Eigen::VectorXd& q) const {
    double max_grad = 0.0;
    for (size_t i = 0; i < n_bodies_; ++i) {
        const double r = q.segment<3>(i * 3).norm();
        if (r < MIN_RADIUS_AU) continue;
        double grad = std::abs(2.0 * gms_[i] / (r * r * r));
        if (i == 0 && j2_ != 0.0) {  // Primary only
            const double r2 = r * r;
            grad +=
                std::abs(4.0 * gms_[i] * j2_ * r_eq_ * r_eq_ / (r2 * r2 * r));
        }
        max_grad = std::max(max_grad, grad);
    }
    return max_grad;
}

Eigen::Matrix3d AASIntegrator::compute_hessian(
    const Eigen::VectorXd& q_body) const {
    const double r = q_body.norm();
    const double r3 = r * r * r;
    const double r5 = r3 * r * r;

    Eigen::Matrix3d I = Eigen::Matrix3d::Identity();
    // Use gms_[0]: simplified — primary field for relative/absolute step
    Eigen::Matrix3d H = (-gms_[0] / r3) * I +
                        (3.0 * gms_[0] / r5) * (q_body * q_body.transpose());
    return H;
}

/**
 * @brief Hamiltonian (Total Energy) for drift monitoring
 */
double AASIntegrator::compute_total_energy(const Eigen::VectorXd& q,
                                           const Eigen::VectorXd& p) const {
    double r = q.head<3>().norm();
    double kinetic = 0.5 * p.head<3>().squaredNorm();
    double potential = -gms_[0] / r;
    if (j2_ != 0.0) {
        double r2 = r * r;
        double z = q[2];
        potential += (gms_[0] * j2_ * r_eq_ * r_eq_ / (2.0 * r2 * r)) *
                     (3.0 * (z * z / r2) - 1.0);
    }
    return kinetic + potential;
}

/**
 * @brief Shadow Hamiltonian (Modified Hamiltonian) for Yoshida-4
 * The O(h^4) correction provides a non-secular energy error metric.
 * Derived from Poisson Algebra expansion — Yoshida 1990, eq. (3.7).
 */
double AASIntegrator::compute_modified_hamiltonian(const Eigen::VectorXd& q,
                                                   const Eigen::VectorXd& p,
                                                   double h) const {
    double H0 = compute_total_energy(q, p);

    const double sigma_4 = (2.0 * std::pow(w1, 4) + std::pow(w0, 4)) / 24.0;

    const double r = q.head<3>().norm();
    const double r3 = r * r * r;
    const double V_pp = gms_[0] / r3;
    const double gradV = gms_[0] / (r * r);
    const double term_V = (gradV * gradV) * V_pp;

    const Eigen::Matrix3d H_hess = compute_hessian(q);
    const double pHp = p.dot(H_hess * p);
    const double term_T = pHp * V_pp;

    const double correction = std::pow(h, 4) * sigma_4 * (term_V + term_T);

    return H0 + correction;
}

void AASIntegrator::symplectic_step(const DerivativeFunction& f, double t,
                                    Eigen::VectorXd& q, Eigen::VectorXd& p,
                                    Eigen::MatrixXd& phi, double ds) {
    // Time advances with the drifts (it is the coordinate conjugate to the
    // energy in the extended phase space): each kick sees the planets at its
    // own epoch. Before 2026-12-05 every kick used the start of the step: on
    // (9091), one year with precision 1e-4, 4.87 km from Horizons.
    double stage_time = t;
    auto drift = [&](double h) {
        compensated_add(q, kahan_q_, p * h);
        stage_time += h;
        if (phi.size() > 0) {
            const size_t n6 = n_bodies_ * 6;
            const size_t n3 = n_bodies_ * 3;
            phi.block(0, 0, n3, n6) += h * phi.block(n3, 0, n3, n6);
        }
    };
    // The force model has velocity-dependent terms (relativity, Yarkovsky).
    // Evaluated with the velocity at the start of the kick they make the whole
    // scheme first order: (1566) Icarus, one year, AAS - RKF78 was 2.50 km at
    // precision 1e-4 and 0.24 km at 1e-5 (0.0004 km without relativity). The
    // kick uses the velocity at its midpoint (one predictor evaluation), second
    // order and symmetric, so the Yoshida composition stays fourth order.
    auto kick = [&](double h) {
        const Eigen::VectorXd force_start =
            f(stage_time, join_state(q, p)).tail(n_bodies_ * 3);
        const Eigen::VectorXd p_mid = p + 0.5 * h * force_start;
        const Eigen::VectorXd force =
            f(stage_time, join_state(q, p_mid)).tail(n_bodies_ * 3);
        stats_.num_function_evals++;
        compensated_add(p, kahan_p_, force * h);
        if (phi.size() > 0) {
            const size_t n3 = n_bodies_ * 3;
            const size_t n6 = n_bodies_ * 6;
            for (size_t i = 0; i < n_bodies_; ++i) {
                Eigen::Matrix3d JF = compute_hessian(q.segment<3>(i * 3));
                phi.block(n3 + i * 3, 0, 3, n6) +=
                    h * JF * phi.block(i * 3, 0, 3, n6);
            }
        }
        stats_.num_function_evals++;
    };
    auto yoshida4 = [&](double h) {
        drift(c1 * h);
        kick(d1 * h);
        drift(c2 * h);
        kick(d2 * h);
        drift(c2 * h);
        kick(d1 * h);
        drift(c1 * h);
    };
    if (order_ == 6) {
        // Triple jump of the 4th-order scheme (Yoshida 1990): order 6.
        const double z1 = 1.0 / (2.0 - std::pow(2.0, 1.0 / 5.0));
        const double z0 = 1.0 - 2.0 * z1;
        yoshida4(z1 * ds);
        yoshida4(z0 * ds);
        yoshida4(z1 * ds);
    } else {
        yoshida4(ds);
    }
}

double AASIntegrator::estimate_step_size(const Eigen::VectorXd& q,
                                         const Eigen::VectorXd& p,
                                         double target_dt) const {
    if (fixed_step_days_ > 0.0) return std::min(fixed_step_days_, target_dt);
    double min_r_au = 1e20;
    for (size_t i = 0; i < n_bodies_; ++i)
        min_r_au = std::min(min_r_au, q.segment<3>(i * 3).norm());

    if (!std::isfinite(min_r_au)) return MIN_STEP_SIZE_DAYS;

    // Sundman step: ds = epsilon / sqrt(rho(H(q)))
    // rho(H) = 2*mu/r^3 [AU^-3 day^-2] (spectral radius of potential Hessian)
    // For Keplerian orbit: dt = epsilon * r^(3/2) / sqrt(mu)
    // giving |ΔE/E| ~ (dt/T)^4 for Yoshida-4.  (Preto & Tremaine 1999)
    const double rho_H = compute_force_gradient(q);
    const double g_n =
        precision_ / std::sqrt(std::max(rho_H, MIN_GRADIENT_FLOOR));

    // Symmetrized via harmonic mean for time-reversibility (Preto & Tremaine
    // 1999)
    const Eigen::VectorXd q_next = q + p * g_n;
    const double rho_H_next = compute_force_gradient(q_next);
    const double g_p =
        precision_ / std::sqrt(std::max(rho_H_next, MIN_GRADIENT_FLOOR));
    double g_avg = 2.0 * g_n * g_p / (g_n + g_p);

    // Hard upper bound: 5% of local Keplerian period
    const double T_local =
        constants::TWO_PI * std::sqrt(min_r_au * min_r_au * min_r_au / gms_[0]);
    g_avg = std::min(g_avg, T_local / PERIOD_FRACTION_LIMIT);

    g_avg = std::clamp(g_avg, MIN_STEP_SIZE_DAYS, MAX_STEP_SIZE_DAYS);

    // Perihelion protection: r < 2 R_sun
    if (min_r_au < PERIHELION_RADIUS_AU)
        g_avg = std::min(g_avg, PERIHELION_MAX_STEP_DAYS);

    return std::min(g_avg, target_dt);
}

Eigen::VectorXd AASIntegrator::finalize_state_phi(
    const Eigen::VectorXd& q, const Eigen::VectorXd& p,
    const Eigen::MatrixXd& phi) const {
    const size_t n6 = n_bodies_ * 6;
    Eigen::VectorXd r(n6 + n6 * n6);
    r.head(n_bodies_ * 3) = q;
    r.segment(n_bodies_ * 3, n_bodies_ * 3) = p;
    r.tail(n6 * n6) = Eigen::Map<const Eigen::VectorXd>(phi.data(), n6 * n6);
    return r;
}

Eigen::VectorXd AASIntegrator::integrate(const DerivativeFunction& f,
                                         const Eigen::VectorXd& y0, double t0,
                                         double tf) {
    stats_.reset();
    double t = t0, dir = (tf > t0) ? 1.0 : -1.0;
    Eigen::VectorXd q, p;
    split_state(y0, q, p);
    Eigen::MatrixXd phi = init_phi_from_state(y0);
    reset_compensation(q.size());

    while (std::abs(tf - t) > constants::DEFAULT_TOLERANCE &&
           stats_.num_steps < MAX_INTEGRATION_STEPS) {
        const double dt = take_step(f, t, q, p, phi, std::abs(tf - t), dir);
        advance_time(t, dt * dir);
        stats_.num_steps++;
    }
    stats_.final_time = t;
    throw_if_not_reached(t, tf);
    return (phi.size() > 0) ? finalize_state_phi(q, p, phi) : join_state(q, p);
}

void AASIntegrator::integrate_steps(const DerivativeFunction& f,
                                    const Eigen::VectorXd& y0, double t0,
                                    double tf, std::vector<double>& t_out,
                                    std::vector<Eigen::VectorXd>& y_out) {
    stats_.reset();
    t_out.clear();
    y_out.clear();
    double t = t0, dir = (tf > t0) ? 1.0 : -1.0;
    Eigen::VectorXd q, p;
    split_state(y0, q, p);
    Eigen::MatrixXd phi = init_phi_from_state(y0);

    reset_compensation(q.size());
    t_out.push_back(t);
    y_out.push_back(y0);
    while (std::abs(tf - t) > constants::DEFAULT_TOLERANCE &&
           stats_.num_steps < MAX_INTEGRATION_STEPS) {
        const double dt = take_step(f, t, q, p, phi, std::abs(tf - t), dir);
        advance_time(t, dt * dir);
        stats_.num_steps++;
        t_out.push_back(t);
        y_out.push_back((phi.size() > 0) ? finalize_state_phi(q, p, phi)
                                         : join_state(q, p));
    }
    throw_if_not_reached(t, tf);
}

std::vector<Eigen::VectorXd> AASIntegrator::integrate_at(
    const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
    const std::vector<double>& t_targets) {
    stats_.reset();
    std::vector<Eigen::VectorXd> res;
    res.reserve(t_targets.size());
    double t = t0;
    Eigen::VectorXd q, p;
    split_state(y0, q, p);
    Eigen::MatrixXd phi = init_phi_from_state(y0);
    reset_compensation(q.size());

    for (double target : t_targets) {
        double dir = (target > t) ? 1.0 : -1.0;
        while (std::abs(target - t) > constants::DEFAULT_TOLERANCE &&
               stats_.num_steps < MAX_INTEGRATION_STEPS) {
            const double dt =
                take_step(f, t, q, p, phi, std::abs(target - t), dir);
            advance_time(t, dt * dir);
            stats_.num_steps++;
        }
        throw_if_not_reached(t, target);
        res.push_back((phi.size() > 0) ? finalize_state_phi(q, p, phi)
                                       : join_state(q, p));
    }
    return res;
}

// Sundman step of the state q: precision / sqrt(spectral radius of the central
// potential Hessian), capped at 1/20 of the local Keplerian period.
double AASIntegrator::sundman_step(const Eigen::VectorXd& q) const {
    double min_r_au = 1e20;
    for (size_t i = 0; i < n_bodies_; ++i)
        min_r_au = std::min(min_r_au, q.segment<3>(i * 3).norm());
    if (!std::isfinite(min_r_au)) return MIN_STEP_SIZE_DAYS;
    double g = precision_ / std::sqrt(std::max(compute_force_gradient(q),
                                               MIN_GRADIENT_FLOOR));
    const double T_local =
        constants::TWO_PI * std::sqrt(min_r_au * min_r_au * min_r_au / gms_[0]);
    g = std::min(g, T_local / PERIOD_FRACTION_LIMIT);
    g = std::clamp(g, MIN_STEP_SIZE_DAYS, MAX_STEP_SIZE_DAYS);
    if (min_r_au < PERIHELION_RADIUS_AU)
        g = std::min(g, PERIHELION_MAX_STEP_DAYS);
    return g;
}

// One step. With the time-symmetric option the step satisfies
// h = (g(q_n) + g(q_n+1)) / 2, so the map is time-reversible: an adaptive step
// chosen from the start state alone makes the energy drift linearly (two-body
// e = 0.6, precision 0.08: -7.2e-9 every 50 orbits).
double AASIntegrator::take_step(const DerivativeFunction& f, double t,
                                Eigen::VectorXd& q, Eigen::VectorXd& p,
                                Eigen::MatrixXd& phi, double remaining,
                                double dir) {
    if (!time_symmetric_step_ || fixed_step_days_ > 0.0) {
        const double dt = estimate_step_size(q, p, remaining);
        symplectic_step(f, t, q, p, phi, dt * dir);
        return dt;
    }
    const Eigen::VectorXd q0 = q, p0 = p, kq0 = kahan_q_, kp0 = kahan_p_;
    const Eigen::MatrixXd phi0 = phi;
    const double g0 = sundman_step(q0);
    double dt = std::min(g0, remaining);
    // The fixed point must be converged: with 2 or 3 iterations the energy
    // still drifted (+7.3e-8 and -5.4e-9 over 200 orbits, e = 0.6, precision
    // 0.08).
    for (int iter = 0; iter < 6; ++iter) {
        q = q0;
        p = p0;
        phi = phi0;
        kahan_q_ = kq0;
        kahan_p_ = kp0;
        symplectic_step(f, t, q, p, phi, dt * dir);
        const double next = std::min(0.5 * (g0 + sundman_step(q)), remaining);
        if (std::abs(next - dt) <= 1e-12 * dt) break;
        dt = next;
    }
    return dt;
}

// Compensated (Kahan) summation of the many small increments of q, p and t.
// With ~1e5-1e7 steps the rounding of plain additions grows and, below
// precision 1e-4, dominated the error (two-body, 1000 days: 2.1e-4 km at 1e-4,
// 3.9e-3 km at 1e-6 before 2026-12-05).
void AASIntegrator::reset_compensation(Eigen::Index n) {
    kahan_q_ = Eigen::VectorXd::Zero(n);
    kahan_p_ = Eigen::VectorXd::Zero(n);
    kahan_t_ = 0.0;
}

void AASIntegrator::compensated_add(Eigen::VectorXd& x, Eigen::VectorXd& c,
                                    const Eigen::VectorXd& delta) {
    const Eigen::VectorXd y = delta - c;
    const Eigen::VectorXd sum = x + y;
    c = (sum - x) - y;
    x = sum;
}

void AASIntegrator::advance_time(double& t, double dt) {
    const double y = dt - kahan_t_;
    const double sum = t + y;
    kahan_t_ = (sum - t) - y;
    t = sum;
}

// The step limit used to end the loop silently and return the state at an
// earlier time labelled with the requested one: a two-body orbit with precision
// 1e-6 stopped after ~3300 days and came back 110 degrees behind in mean
// anomaly.
void AASIntegrator::throw_if_not_reached(double t, double target) const {
    if (std::abs(target - t) <= constants::DEFAULT_TOLERANCE) return;
    throw std::runtime_error(
        "AASIntegrator: step limit (" + std::to_string(MAX_INTEGRATION_STEPS) +
        ") reached at t = " + std::to_string(t) +
        " before the requested t = " + std::to_string(target) +
        "; use a larger precision parameter (e.g. 1e-4) or a shorter arc");
}

}  // namespace astdyn::propagation
