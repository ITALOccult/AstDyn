/**
 * @file RadauAttempts.hpp
 * @brief Step attempts of a Radau integration: limits and the step to retry.
 */
#ifndef ASTDYN_SRC_PROPAGATION_RADAU_ATTEMPTS_HPP
#define ASTDYN_SRC_PROPAGATION_RADAU_ATTEMPTS_HPP

#include "RadauNewton.hpp"

namespace astdyn::propagation::radau {

/// Bookkeeping of the step attempts. work_h is the persistent working step:
/// shortening a step to land on the target is temporary, and a rejected
/// step is retried with the smaller size adaptive_step left in pending_h
/// instead of proposing the same `tf - t` forever.
struct Attempts {
    double work_h;
    double pending_h = 0.0;
    bool has_pending = false;
    int total = 0;
    int consecutive_rejections = 0;
};

/// Counts an attempt of step @p walk.h; throws std::runtime_error past the
/// limits of attempts or of consecutive rejections.
void count_attempt(Attempts& attempts, const Walk& walk);

/// Step to try next: the pending one after a rejection, else the working one.
double candidate_step(const Attempts& attempts);

/// Bookkeeping after an accepted step; a step shortened to reach the target
/// does not change the working step.
void record_accepted(Attempts& attempts, double h, bool is_clamped);

/// Bookkeeping after a rejected step: retry with @p h.
void record_rejected(Attempts& attempts, double h);

}  // namespace astdyn::propagation::radau

#endif  // ASTDYN_SRC_PROPAGATION_RADAU_ATTEMPTS_HPP
