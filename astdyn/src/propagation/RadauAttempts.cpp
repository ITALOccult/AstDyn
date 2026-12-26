/**
 * @file RadauAttempts.cpp
 * @brief Step attempts of a Radau integration.
 */
#include "RadauAttempts.hpp"

#include <cmath>

#include "astdyn/propagation/RadauCoefficients.hpp"

#include <stdexcept>
#include <string>

namespace astdyn::propagation::radau {

namespace {

[[noreturn]] void throw_stopped(const char* reason, const Walk& walk) {
    throw std::runtime_error(std::string("RadauIntegrator: ") + reason +
                             " (t=" + std::to_string(walk.t) +
                             ", h=" + std::to_string(walk.h) + ")");
}

}  // namespace

void count_attempt(Attempts& attempts, const Walk& walk) {
    if (++attempts.total > MAX_STEP_ATTEMPTS)
        throw_stopped("superato il limite di passi", walk);
    if (attempts.consecutive_rejections > MAX_CONSECUTIVE_REJECTIONS)
        throw_stopped("troppi rifiuti consecutivi", walk);
}

double candidate_step(const Attempts& attempts) {
    return attempts.has_pending ? attempts.pending_h : attempts.work_h;
}

StepSize step_size_to(double tf, Walk& walk, double candidate) {
    const bool is_clamped = std::abs(tf - walk.t) < std::abs(candidate);
    walk.h = is_clamped ? (tf - walk.t) : candidate;
    return is_clamped ? StepSize::SHORTENED : StepSize::CONTROLLED;
}

void record_accepted(Attempts& attempts, double h, StepSize size) {
    attempts.consecutive_rejections = 0;
    attempts.has_pending = false;
    if (size == StepSize::CONTROLLED) attempts.work_h = h;
}

void record_rejected(Attempts& attempts, double h) {
    ++attempts.consecutive_rejections;
    attempts.pending_h = h;
    attempts.has_pending = true;
}

}  // namespace astdyn::propagation::radau
