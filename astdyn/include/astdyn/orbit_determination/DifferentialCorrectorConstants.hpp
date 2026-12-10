/**
 * @file DifferentialCorrectorConstants.hpp
 * @brief Fixed choices of the differential corrector (constants only).
 */

#ifndef ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_CONSTANTS_HPP
#define ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_CONSTANTS_HPP

namespace astdyn::orbit_determination::differential_correction {

/// RMS before the first iteration: any real fit improves on it.
inline constexpr double INITIAL_PREVIOUS_RMS_ARCSEC = 1e18;
/// Correction norm [AU, AU/d] below which the fit has converged.
inline constexpr double MIN_CORRECTION_NORM = 1e-12;
/// Above this RMS the orbit is still far off: outliers are not rejected.
inline constexpr double MAX_RMS_FOR_OUTLIER_RAMP_ARCSEC = 1000.0;

}  // namespace astdyn::orbit_determination::differential_correction

#endif  // ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_CONSTANTS_HPP
