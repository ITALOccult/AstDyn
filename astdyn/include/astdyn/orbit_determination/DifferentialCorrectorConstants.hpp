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
/// Numbers of the radial, transverse and normal A_k.
inline constexpr int NONGRAV_A1 = 1;
inline constexpr int NONGRAV_A2 = 2;
inline constexpr int NONGRAV_A3 = 3;
/// Unit of the fitted A_k [au/day^2]: the size of a measured A2 keeps the
/// normal matrix balanced.
inline constexpr double NONGRAV_FIT_UNIT_AU_D2 = 1e-14;
/// Step of the central differences of the A_k, in that unit: the
/// acceleration is linear in A_k, so the step only has to rise well above
/// the noise of the integration (1e-14 au/day^2 moves a main-belt asteroid
/// by tens of km in ten years).
inline constexpr double NONGRAV_STEP_UNITS = 1.0;

}  // namespace astdyn::orbit_determination::differential_correction

#endif  // ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_CONSTANTS_HPP
