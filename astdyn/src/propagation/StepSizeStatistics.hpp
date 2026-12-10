/**
 * @file StepSizeStatistics.hpp
 * @brief Smallest and largest step of an integration.
 */
#ifndef ASTDYN_SRC_PROPAGATION_STEP_SIZE_STATISTICS_HPP
#define ASTDYN_SRC_PROPAGATION_STEP_SIZE_STATISTICS_HPP

#include "astdyn/propagation/Integrator.hpp"

namespace astdyn::propagation {

/// Records a step size in the smallest and largest step statistics.
void record_step_size(IntegrationStatistics& stats, double h_abs);

}  // namespace astdyn::propagation

#endif  // ASTDYN_SRC_PROPAGATION_STEP_SIZE_STATISTICS_HPP
