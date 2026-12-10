/**
 * @file GRKNTrip.cpp
 * @brief Checkpoints of a GRKN integration.
 */
#include "GRKNTrip.hpp"

#include <stdexcept>
#include <string>

namespace astdyn::propagation::grkn {

namespace {

bool has_checkpoint_left(const Trip& trip) {
    return trip.next_checkpoint < trip.checkpoints.size();
}

bool is_reached(double checkpoint, double t, double h) {
    return (h > 0 && checkpoint <= t) || (h < 0 && checkpoint >= t);
}

}  // namespace

double toward_end(const Trip& trip, const Orbit& orbit) {
    return (trip.t_end > orbit.t) ? 1.0 : -1.0;
}

double next_stop(const Trip& trip) {
    return has_checkpoint_left(trip) ? trip.checkpoints[trip.next_checkpoint]
                                     : trip.t_end;
}

void record_passed(Trip& trip, const Orbit& orbit, double h) {
    while (has_checkpoint_left(trip) &&
           is_reached(trip.checkpoints[trip.next_checkpoint], orbit.t, h))
        record_current(trip, orbit);
}

void record_step(Trip& trip, const Orbit& orbit) {
    if (!trip.step_times) return;
    trip.step_times->push_back(orbit.t);
    trip.states.push_back(state_vector(orbit));
}

void record_current(Trip& trip, const Orbit& orbit) {
    trip.states.push_back(state_vector(orbit));
    trip.next_checkpoint++;
}

void check_step_limit(const IntegrationStatistics& stats, const Orbit& orbit,
                      const Trip& trip) {
    if (stats.num_steps > MAX_STEPS)
        throw std::runtime_error(
            "GRKNIntegrator: more than 1e6 steps at t = " +
            std::to_string(orbit.t) + " before t = " +
            std::to_string(trip.t_end));
}

void record_remaining(Trip& trip, const Orbit& orbit) {
    while (has_checkpoint_left(trip)) record_current(trip, orbit);
}

}  // namespace astdyn::propagation::grkn
