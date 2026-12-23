#pragma once
/// O - C of the occultations used by a fit, in the log.

#include "astdyn/AstDynEngine.hpp"

namespace astdyn::pipeline {

/// O - C [mas] and chi-square of each occultation for the fitted orbit: over
/// 8 Carpino's rejection leaves it out.
void report_occultation_residuals(AstDynEngine& fitter);

}  // namespace astdyn::pipeline
