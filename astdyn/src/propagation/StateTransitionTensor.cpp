/**
 * @file StateTransitionTensor.cpp
 * @brief Joint (state, Phi, Psi) propagation, AAS adaptive Drift-Kick-Drift.
 *
 * Step control replicates AASIntegrator::estimate_step_size (force-gradient
 * metric, harmonic mean of the endpoint step lengths, min-period ceiling,
 * clamp).  The STM/STT sub-updates are Eqs. (B7)-(B11); the composition is
 * the seven-stage Yoshida-4 palindrome (Eq. B12).
 */

#include "astdyn/propagation/StateTransitionTensor.hpp"

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>

namespace astdyn::propagation {

using astdyn::Matrix3d;
using astdyn::Matrix6d;
using astdyn::Vector3d;
using astdyn::math::Tensor3;
using astdyn::math::Tensor6;
using namespace stt;

TensorTransport::TensorTransport(std::shared_ptr<const ForceField> force,
                                 double precision)
    : force_(std::move(force)), precision_(precision) {
    const double k = std::pow(2.0, CUBE_ROOT_EXPONENT);
    const double w1 = 1.0 / (2.0 - k);
    const double w0 = 1.0 - 2.0 * w1;
    d1_ = w1;
    d2_ = w0;
    c1_ = w1 / 2.0;
    c2_ = (w1 + w0) / 2.0;
}

double TensorTransport::metric_step(const Vector3d& q, const Vector3d& p,
                                    time::EpochTDB t) const {
    const double sp = precision_ * STEP_PRECISION_SCALE;
    const double g_n =
        sp / std::sqrt(std::max(force_->gradient_spectral_radius(t, q),
                                MIN_SPECTRAL_RADIUS));
    const Vector3d q_next = q + p * g_n;
    const double g_p =
        sp / std::sqrt(std::max(force_->gradient_spectral_radius(t, q_next),
                                MIN_SPECTRAL_RADIUS));
    return 2.0 * g_n * g_p / (g_n + g_p);
}

// --- AAS force-gradient metric: max local |2 mu / r^3| (+ J2), all bodies -
double TensorTransport::estimate_step(const Vector3d& q, const Vector3d& p,
                                      double target_dt,
                                      time::EpochTDB t) const {
    // Clamp di sicurezza sul passo: distanza dal corpo centrale (termine
    // dominante). I perturbatori entrano nella metrica via
    // gradient_spectral_radius.
    const double min_r = q.norm();
    if (!std::isfinite(min_r)) return MIN_STEP_DAYS;
    const double T_min =
        astdyn::constants::TWO_PI *
        std::sqrt(min_r * min_r * min_r / force_->settings().central_body_gm);
    double g_avg = std::min(metric_step(q, p, t), T_min / STEPS_PER_MIN_PERIOD);
    g_avg = std::clamp(g_avg, MIN_STEP_DAYS, MAX_STEP_DAYS);
    return std::min(g_avg, target_dt);
}

namespace {

/// Position rows of the state transition matrix.
using PositionRows = Eigen::Matrix<double, SPACE_DIMENSIONS, STATE_SIZE>;

/// First and second derivatives of the acceleration in the position.
struct AccelerationGradients {
    Matrix3d first;
    Tensor3 second;
};

/// Velocity slices of the STT after a kick of length @p h (Eq. B8).
static void kick_tensor(astdyn::math::Tensor6& psi, double h,
                        const AccelerationGradients& gradients,
                        const PositionRows& Phi_pos) {
    for (int i = 0; i < SPACE_DIMENSIONS; ++i) {
        Matrix6d gpsi = Matrix6d::Zero();
        for (int j = 0; j < SPACE_DIMENSIONS; ++j)
            gpsi += gradients.first(i, j) * psi.slice(j);
        psi.slice(SPACE_DIMENSIONS + i) +=
            h * (gpsi + Matrix6d(gradients.second.contract_bilinear<STATE_SIZE>(
                            i, Phi_pos)));
    }
}

}  // namespace

// --- Kick K(h): p += h a; momentum-row STM/STT updates (Eqs. B7-B8)
void TensorTransport::kick(Transport& transport, double h,
                           time::EpochTDB t) const {
    // ForceField restituisce gia dA/dr = -U_ij e dA/dr2 = -U_ijk
    // (validato via differenze finite): nessuna negazione qui.
    const Vector3d& q = transport.q;
    const AccelerationGradients gradients{
        force_->acceleration_gradient(t, q, transport.p),
        force_->acceleration_second_gradient(t, q, transport.p)};
    transport.p += h * force_->compute_acceleration(t, q, transport.p);
    const PositionRows Phi_pos = transport.phi.topRows<SPACE_DIMENSIONS>();
    transport.phi.bottomRows<SPACE_DIMENSIONS>() +=
        h * (gradients.first * Phi_pos);  // B7
    kick_tensor(transport.psi, h, gradients, Phi_pos);
}

// --- Drift D(h): q += h p; position-row STM/STT updates (Eqs. B10-B11)
void TensorTransport::drift(Transport& transport, double h) const {
    transport.q += h * transport.p;
    transport.phi.topRows<SPACE_DIMENSIONS>() +=
        h * transport.phi.bottomRows<SPACE_DIMENSIONS>();  // (B10)
    for (int i = 0; i < SPACE_DIMENSIONS; ++i)             // (B11)
        transport.psi.slice(i) += h * transport.psi.slice(SPACE_DIMENSIONS + i);
}

// --- one seven-stage Yoshida-4 macro-step (Eq. B12) --------------------------
void TensorTransport::step(Transport& transport, double dt,
                           time::EpochTDB t) const {
    drift(transport, c1_ * dt);
    kick(transport, d1_ * dt, t);
    drift(transport, c2_ * dt);
    kick(transport, d2_ * dt, t);
    drift(transport, c2_ * dt);
    kick(transport, d1_ * dt, t);
    drift(transport, c1_ * dt);
}

StateTransitionTensor::State StateTransitionTensor::to_state(
    const Vector3d& q, const Vector3d& p, time::EpochTDB t,
    const astdyn::physics::GravitationalParameter& gm) const {
    using astdyn::physics::Distance;
    using astdyn::physics::Velocity;
    const auto pos = astdyn::math::Vector3<Frame, Distance>::from_si(
        Distance::from_au(q[0]).to_m(), Distance::from_au(q[1]).to_m(),
        Distance::from_au(q[2]).to_m());
    const auto vel = astdyn::math::Vector3<Frame, Velocity>::from_si(
        Velocity::from_au_d(p[0]).to_ms(), Velocity::from_au_d(p[1]).to_ms(),
        Velocity::from_au_d(p[2]).to_ms());
    return State(t, pos, vel, gm);
}

StateTransitionTensor::Transport TensorTransport::start(const State& x0) {
    const Eigen::Matrix<double, STATE_SIZE, 1> y0 = x0.to_eigen_au_aud();
    // psi is zero-initialised.
    return Transport{y0.head<SPACE_DIMENSIONS>(), y0.tail<SPACE_DIMENSIONS>(),
                     Matrix6d::Identity(), Tensor6{}};
}

StateTransitionTensor::StepReport StateTransitionTensor::advance(
    Transport& transport, const State& x0, double span_days) const {
    using time::TimeDuration;
    const double dir = (span_days >= 0.0) ? 1.0 : -1.0;
    StepReport report{0, STEP_REPORT_START_DAYS, 0.0};
    double elapsed = 0.0;
    while (elapsed < std::abs(span_days) - END_TOLERANCE_DAYS) {
        // Passo stimato con i perturbatori a inizio passo; la forza li valuta
        // a META PASSO: errore del secondo ordine invece del primo (Giove fa
        // ~11 Mkm in 10 giorni).
        const double g = estimate_step(
            transport.q, transport.p, std::abs(span_days) - elapsed,
            x0.epoch + TimeDuration::from_days(dir * elapsed));
        step(transport, dir * g,
             x0.epoch + TimeDuration::from_days(dir * elapsed) +
                 TimeDuration::from_days(dir * g / 2.0));
        elapsed += g;
        ++report.n_steps;
        report.g_min_days = std::min(report.g_min_days, g);
        report.g_max_days = std::max(report.g_max_days, g);
    }
    return report;
}

StateTransitionTensor::Result StateTransitionTensor::propagate(
    const State& x0, time::EpochTDB t1) const {
    Transport transport = start(x0);
    const double span = (t1 - x0.epoch).to_days();  // forward: span >= 0
    // Il numero di passi e la loro ampiezza: il dato che non ho mai guardato
    // mentre tiravo a indovinare sulla causa dell'errore.
    const StepReport report = advance(transport, x0, span);
    if (std::getenv("ASTDYN_STT_STEPS")) {
        std::cerr << "[stt] " << report.n_steps << " passi su "
                  << std::abs(span) << " giorni" << "   g in ["
                  << report.g_min_days << ", " << report.g_max_days << "] d"
                  << "   precisione " << precision_ << "\n";
    }
    return Result{to_state(transport.q, transport.p, t1, x0.gm), transport.phi,
                  transport.psi};
}

StateTransitionTensor::Result StateTransitionTensor::propagate_fixed(
    const State& x0, time::EpochTDB t1, int n_steps) const {
    Transport transport = start(x0);
    const double dt = (t1 - x0.epoch).to_days() / static_cast<double>(n_steps);

    for (int i = 0; i < n_steps; ++i) {
        const auto ti = x0.epoch + time::TimeDuration::from_days(dt * i);
        step(transport, dt, ti);
    }
    return Result{to_state(transport.q, transport.p, t1, x0.gm), transport.phi,
                  transport.psi};
}

}  // namespace astdyn::propagation
