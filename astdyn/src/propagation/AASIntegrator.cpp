/**
 * @file AASIntegrator.cpp
 * @brief AAS Adaptive Symplectic Integrator Implementation (Time-Transformed)
 */

#include "astdyn/propagation/AASIntegrator.hpp"

#include "AASState.hpp"
#include "AASStep.hpp"
#include "astdyn/propagation/AASCoefficients.hpp"

#include <cmath>
#include <stdexcept>

namespace astdyn::propagation {

AASConfiguration::AASConfiguration(double precision, std::vector<double> gms)
    : settings_{precision,
                AAS_DEFAULT_ORDER,
                0.0,
                false,
                {gms, gms.size(), 0.0, SUN_EQUATORIAL_RADIUS_AU},
                false} {}

void AASConfiguration::set_order(int order) {
    if (order != aas::ORDER_FOUR && order != aas::ORDER_SIX)
        throw std::invalid_argument("AASIntegrator: order must be 4 or 6");
    settings_.order = order;
}

void AASIntegrator::set_central_body(double mu, double J2, double R_eq) {
    auto& gms = settings_.field.gms;
    if (gms.empty())
        gms.push_back(mu);
    else
        gms[0] = mu;
    settings_.field.j2 = J2;
    settings_.field.r_eq = R_eq;
}

Eigen::VectorXd AASIntegrator::integrate(const DerivativeFunction& f,
                                         const Eigen::VectorXd& y0, double t0,
                                         double tf) {
    stats_.reset();
    auto walk = aas::walk_from_state(t0, y0, settings_.field.n_bodies);
    aas::reset_compensation(compensation_, walk.q.size());
    travel(f, walk, tf, nullptr);
    stats_.final_time = walk.t;
    aas::throw_if_not_reached(walk.t, tf);
    return aas::state_of(walk, settings_.field.n_bodies);
}

void AASIntegrator::integrate_steps(const DerivativeFunction& f,
                                    const Eigen::VectorXd& y0,
                                    IntegrationSpan span, StepHistory& out) {
    stats_.reset();
    out.t.clear();
    out.y.clear();
    auto walk = aas::walk_from_state(span.t0, y0, settings_.field.n_bodies);
    aas::reset_compensation(compensation_, walk.q.size());
    out.t.push_back(span.t0);
    out.y.push_back(y0);
    travel(f, walk, span.tf, &out);
    aas::throw_if_not_reached(walk.t, span.tf);
}

std::vector<Eigen::VectorXd> AASIntegrator::integrate_at(
    const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
    const std::vector<double>& t_targets) {
    stats_.reset();
    std::vector<Eigen::VectorXd> results;
    results.reserve(t_targets.size());
    auto walk = aas::walk_from_state(t0, y0, settings_.field.n_bodies);
    aas::reset_compensation(compensation_, walk.q.size());
    for (double target : t_targets) {
        travel(f, walk, target, nullptr);
        aas::throw_if_not_reached(walk.t, target);
        results.push_back(aas::state_of(walk, settings_.field.n_bodies));
    }
    return results;
}

void AASIntegrator::travel(const DerivativeFunction& f, aas::Walk& walk,
                           double target, StepHistory* out) {
    const double direction = (target > walk.t) ? 1.0 : -1.0;
    const aas::StepTarget step_target{f, walk, compensation_, stats_};
    while (std::abs(target - walk.t) > constants::DEFAULT_TOLERANCE &&
           stats_.num_steps < aas::MAX_INTEGRATION_STEPS) {
        const double dt = aas::take_step(
            step_target, settings_, {std::abs(target - walk.t), direction});
        aas::advance_time(compensation_, walk.t, dt * direction);
        stats_.num_steps++;
        if (!out) continue;
        out->t.push_back(walk.t);
        out->y.push_back(aas::state_of(walk, settings_.field.n_bodies));
    }
}

}  // namespace astdyn::propagation
