/**
 * @file GRKNTrip.hpp
 * @brief Checkpoints of a GRKN integration.
 */
#ifndef ASTDYN_SRC_PROPAGATION_GRKN_TRIP_HPP
#define ASTDYN_SRC_PROPAGATION_GRKN_TRIP_HPP

#include "GRKNStep.hpp"

namespace astdyn::propagation::grkn {

/// Targets on one side of the start, in the order of travel, with their
/// positions in the caller's list.
struct TargetSide {
    std::vector<double> times;
    std::vector<std::size_t> indices;
};

/// The targets before the start (latest first), then those at or after it
/// (earliest first); empty sides are left out.
std::vector<TargetSide> sides_of(double t0, const std::vector<double>& targets);

/// +1 if the end lies ahead of the orbit time, else -1.
double toward_end(const Trip& trip, const Orbit& orbit);

/// The next checkpoint, or the end when none is left.
double next_stop(const Trip& trip);

/// Records the state for every checkpoint the last step (of size @p h)
/// reached or passed.
void record_passed(Trip& trip, const Orbit& orbit, double h);

/// Records time and state after an accepted step, when the trip keeps
/// every step.
void record_step(Trip& trip, const Orbit& orbit);

/// Records the state for the checkpoint at the current time.
void record_current(Trip& trip, const Orbit& orbit);

/// Throws std::runtime_error past grkn::MAX_STEPS accepted steps.
void check_step_limit(const IntegrationStatistics& stats, const Orbit& orbit,
                      const Trip& trip);

/// Counts an accepted step of size h [days]: number of steps and the
/// smallest and largest step size.
void count_accepted_step(IntegrationStatistics& stats, double h);

/// Records the state for the checkpoints left at the end.
void record_remaining(Trip& trip, const Orbit& orbit);

}  // namespace astdyn::propagation::grkn

#endif  // ASTDYN_SRC_PROPAGATION_GRKN_TRIP_HPP
