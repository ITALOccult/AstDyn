/**
 * @file AASStep.cpp
 * @brief One AAS step with its size.
 */
#include "AASStep.hpp"

#include "AASField.hpp"
#include "astdyn/propagation/AASCoefficients.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace astdyn::propagation::aas {

namespace {

/// Walk, compensation and metric at the start of a step, to retry it.
struct StepStart {
    Walk walk;
    AASCompensation compensation;
    double sundman_days;
};

void restore(const StepTarget& target, const StepStart& start) {
    target.walk.q = start.walk.q;
    target.walk.p = start.walk.p;
    target.walk.phi = start.walk.phi;
    target.compensation.q = start.compensation.q;
    target.compensation.p = start.compensation.p;
}

// The step satisfies h = (g(q_n) + g(q_n+1)) / 2, so the map is
// time-reversible: an adaptive step chosen from the start state alone makes
// the energy drift linearly (two-body e = 0.6, precision 0.08: -7.2e-9 every
// 50 orbits). The fixed point must be converged: with 2 or 3 iterations the
// energy still drifted (+7.3e-8 and -5.4e-9 over 200 orbits).
double symmetric_step(const StepTarget& target, const AASSettings& settings,
                      StepRequest request) {
    const StepStart start{target.walk, target.compensation,
                          sundman_step(target.walk.q, settings)};
    double dt = std::min(start.sundman_days, request.remaining);
    for (int iter = 0; iter < SYMMETRIC_STEP_ITERATIONS; ++iter) {
        restore(target, start);
        symplectic_step(target, settings, dt * request.direction);
        const double next = std::min(
            HALF * (start.sundman_days + sundman_step(target.walk.q, settings)),
            request.remaining);
        if (std::abs(next - dt) <= SYMMETRIC_STEP_TOLERANCE * dt) break;
        dt = next;
    }
    return dt;
}

}  // namespace

double take_step(const StepTarget& target, const AASSettings& settings,
                 StepRequest request) {
    if (!settings.is_time_symmetric || settings.fixed_step_days > 0.0) {
        const double dt = estimate_step_size(target.walk.q, target.walk.p,
                                             request.remaining, settings);
        symplectic_step(target, settings, dt * request.direction);
        return dt;
    }
    return symmetric_step(target, settings, request);
}

// The step limit used to end the loop silently and return the state at an
// earlier time labelled with the requested one: a two-body orbit with
// precision 1e-6 stopped after ~3300 days and came back 110 degrees behind
// in mean anomaly.
void throw_if_not_reached(double t, double target) {
    if (std::abs(target - t) <= constants::DEFAULT_TOLERANCE) return;
    throw std::runtime_error(
        "AASIntegrator: step limit (" + std::to_string(MAX_INTEGRATION_STEPS) +
        ") reached at t = " + std::to_string(t) +
        " before the requested t = " + std::to_string(target) +
        "; use a larger precision parameter (e.g. 1e-4) or a shorter arc");
}

}  // namespace astdyn::propagation::aas
