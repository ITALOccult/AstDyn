/**
 * @file GRKNIntegrator.cpp
 * @brief Runge-Kutta-Nystrom 6(4) integrator with optional state
 *        transition matrix.
 */
#include "astdyn/propagation/GRKNIntegrator.hpp"

#include "GRKNStep.hpp"
#include "GRKNTrip.hpp"
#include "GRKNVariational.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace astdyn::propagation {

namespace {

const std::vector<double> NO_CHECKPOINTS;

/// Puts each of @p states at its place of @p indices in @p results.
void scatter(std::vector<Eigen::VectorXd>& results,
             const std::vector<std::size_t>& indices,
             std::vector<Eigen::VectorXd>& states) {
    for (std::size_t k = 0; k < states.size(); ++k)
        results[indices[k]] = std::move(states[k]);
}

}  // namespace

GRKNConfiguration::GRKNConfiguration(const GRKNSettings& settings)
    : settings_(settings) {}

Eigen::VectorXd GRKNIntegrator::integrate(const DerivativeFunction& f,
                                          const Eigen::VectorXd& y0, double t0,
                                          double tf) {
    stats_.reset();
    auto orbit = grkn::orbit_from_state(t0, y0);
    std::vector<Eigen::VectorXd> no_states;
    grkn::Trip trip{tf, NO_CHECKPOINTS, 0, 0.0, no_states};
    travel(f, orbit, trip);
    return grkn::state_vector(orbit);
}

void GRKNIntegrator::integrate_steps(const DerivativeFunction& f,
                                     const Eigen::VectorXd& y0,
                                     IntegrationSpan span, StepHistory& out) {
    stats_.reset();
    auto orbit = grkn::orbit_from_state(span.t0, y0);
    out.t.push_back(span.t0);
    out.y.push_back(y0);
    grkn::Trip trip{span.tf, NO_CHECKPOINTS, 0, 0.0, out.y, &out.t};
    travel(f, orbit, trip);
}

// Targets may lie on both sides of t0 and in any order, as for RKF78: each
// side is a trip from t0. Before, a trip ran to the last target through the
// others in the order given, and a list before t0 sorted in time, as the
// residuals of a fit pass it, came back wrong by up to AU.
std::vector<Eigen::VectorXd> GRKNIntegrator::integrate_at(
    const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
    const std::vector<double>& t_targets) {
    stats_.reset();
    std::vector<Eigen::VectorXd> results(t_targets.size());
    for (const auto& side : grkn::sides_of(t0, t_targets)) {
        auto states = states_at(f, grkn::orbit_from_state(t0, y0), side.times);
        scatter(results, side.indices, states);
    }
    return results;
}

std::vector<Eigen::VectorXd> GRKNIntegrator::states_at(
    const DerivativeFunction& f, grkn::Orbit orbit,
    const std::vector<double>& times) {
    std::vector<Eigen::VectorXd> states;
    grkn::Trip trip{times.back(), times, 0, 0.0, states};
    travel(f, orbit, trip);
    return states;
}

void GRKNIntegrator::travel(const DerivativeFunction& f, grkn::Orbit& orbit,
                            grkn::Trip& trip) {
    trip.h = settings_.initial_step_days * grkn::toward_end(trip, orbit);
    err_prev_ = 1.0;
    while (std::abs(trip.t_end - orbit.t) > grkn::END_TOLERANCE_DAYS)
        advance(f, orbit, trip);
    grkn::record_remaining(trip, orbit);
}

// Steps end exactly on each requested epoch. Before 2026-12-05 the state at
// the end of the step that passed a checkpoint was returned for it.
void GRKNStepper::advance(const DerivativeFunction& f, grkn::Orbit& orbit,
                          grkn::Trip& trip) {
    const double stop = grkn::next_stop(trip);
    if (std::abs(trip.h) > std::abs(stop - orbit.t)) trip.h = stop - orbit.t;
    if (std::abs(trip.h) < grkn::END_TOLERANCE_DAYS) {
        grkn::record_current(trip, orbit);
        trip.h = settings_.initial_step_days * grkn::toward_end(trip, orbit);
        return;
    }
    const auto pair = step_pair(f, orbit, trip.h);
    stats_.num_function_evals += grkn::STAGES;
    if (!pair.high.r.allFinite() || !pair.high.v.allFinite()) {
        stats_.num_rejected_steps++;
        trip.h *= grkn::STEP_HALVING;
        if (std::abs(trip.h) < settings_.min_step_days)
            throw std::runtime_error(
                "GRKNIntegrator: non-finite state below h_min at t = " +
                std::to_string(orbit.t));
        return;
    }
    settle_step(orbit, trip, pair);
}

void GRKNStepper::settle_step(grkn::Orbit& orbit, grkn::Trip& trip,
                              const grkn::StepPair& pair) {
    const double err =
        grkn::error_norm(orbit.phase.r, pair, settings_.tolerance);
    if (err <= 1.0 || std::abs(trip.h) <= settings_.min_step_days) {
        if (orbit.has_stm) advance_orbit_matrix(orbit, pair, trip.h);
        orbit.phase = pair.high;
        orbit.t += trip.h;
        grkn::count_accepted_step(stats_, trip.h);
        err_prev_ = err;
        grkn::record_passed(trip, orbit, trip.h);
        grkn::record_step(trip, orbit);
        trip.h = next_step(orbit, trip, err);
    } else {
        stats_.num_rejected_steps++;
        trip.h *= grkn::STEP_HALVING;
        if (std::abs(trip.h) < settings_.min_step_days)
            trip.h = settings_.min_step_days * grkn::toward_end(trip, orbit);
    }
    grkn::check_step_limit(stats_, orbit, trip);
}

// With the caller's variational equations, f sees the whole state at
// every stage; otherwise only position and velocity.
grkn::StepPair GRKNStepper::step_pair(const DerivativeFunction& f,
                                      const grkn::Orbit& orbit,
                                      double h) const {
    if (orbit.has_stm && settings_.is_variational_from_field)
        return grkn::rkn_step_with_matrix(f, orbit.t, orbit, h);
    return grkn::rkn_step(f, orbit.t, orbit.phase, h);
}

void GRKNStepper::advance_orbit_matrix(grkn::Orbit& orbit,
                                       const grkn::StepPair& pair,
                                       double h) const {
    if (settings_.is_variational_from_field)
        grkn::advance_matrix(orbit.phi, h, pair);
    else
        grkn::propagate_stm(orbit.phi, {orbit.phase, h, pair.k},
                            settings_.central_body);
}

double GRKNStepper::next_step(const grkn::Orbit& orbit, const grkn::Trip& trip,
                              double err) const {
    const double h = grkn::pi_controller(err, err_prev_, trip.h);
    return std::clamp(std::abs(h), settings_.min_step_days,
                      settings_.max_step_days) *
           grkn::toward_end(trip, orbit);
}

}  // namespace astdyn::propagation
