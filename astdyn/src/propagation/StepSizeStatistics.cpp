/**
 * @file StepSizeStatistics.cpp
 * @brief Smallest and largest step of an integration.
 */
#include "StepSizeStatistics.hpp"

#include <algorithm>

namespace astdyn::propagation {

void record_step_size(IntegrationStatistics& stats, double h_abs) {
    if (stats.min_step_size == 0.0)
        stats.min_step_size = h_abs;
    else
        stats.min_step_size = std::min(stats.min_step_size, h_abs);
    stats.max_step_size = std::max(stats.max_step_size, h_abs);
}

}  // namespace astdyn::propagation
