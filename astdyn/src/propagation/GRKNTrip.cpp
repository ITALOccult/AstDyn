/**
 * @file GRKNTrip.cpp
 * @brief Checkpoints of a GRKN integration.
 */
#include "GRKNTrip.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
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

/// Indices of the targets on one side, sorted away from the start.
std::vector<std::size_t> side_indices(double t0,
                                      const std::vector<double>& targets,
                                      double direction) {
    std::vector<std::size_t> all(targets.size());
    std::iota(all.begin(), all.end(), std::size_t{0});
    std::vector<std::size_t> side;
    std::copy_if(all.begin(), all.end(), std::back_inserter(side),
                 [&](std::size_t i) {
                     return direction > 0 ? targets[i] >= t0 : targets[i] < t0;
                 });
    std::stable_sort(side.begin(), side.end(), [&](std::size_t a,
                                                   std::size_t b) {
        return direction * targets[a] < direction * targets[b];
    });
    return side;
}

}  // namespace

std::vector<TargetSide> sides_of(double t0,
                                 const std::vector<double>& targets) {
    std::vector<TargetSide> sides;
    for (const double direction : {-1.0, 1.0}) {
        TargetSide side{{}, side_indices(t0, targets, direction)};
        if (side.indices.empty()) continue;
        for (const std::size_t i : side.indices)
            side.times.push_back(targets[i]);
        sides.push_back(std::move(side));
    }
    return sides;
}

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

void count_accepted_step(IntegrationStatistics& stats, double h) {
    const double size = std::abs(h);
    stats.min_step_size = (stats.num_steps == 0)
                              ? size
                              : std::min(stats.min_step_size, size);
    stats.max_step_size = std::max(stats.max_step_size, size);
    stats.num_steps++;
}

void record_remaining(Trip& trip, const Orbit& orbit) {
    while (has_checkpoint_left(trip)) record_current(trip, orbit);
}

}  // namespace astdyn::propagation::grkn
