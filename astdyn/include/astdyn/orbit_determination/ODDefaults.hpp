/**
 * @file ODDefaults.hpp
 * @brief Default settings of orbit determination (constants only).
 */
#ifndef ASTDYN_OD_DEFAULTS_HPP
#define ASTDYN_OD_DEFAULTS_HPP

namespace astdyn::orbit_determination {

/// Confidence level of the ellipsoid of the OrbFit-style pipeline [sigma].
inline constexpr double PIPELINE_ELLIPSOID_SIGMA = 3.0;

/// Process noise of the extended Kalman filter (diagonal, AU^2 and
/// AU^2/day^2).
inline constexpr double EKF_PROCESS_NOISE = 1e-18;
/// Default astrometric sigma of the extended Kalman filter [arcsec].
inline constexpr double EKF_DEFAULT_SIGMA_ARCSEC = 0.5;

/// Index of an IOD result that used no observation.
inline constexpr int NO_OBSERVATION_INDEX = -1;

/// Gauss IOD: maximum iterations.
inline constexpr int GAUSS_MAX_ITERATIONS = 50;
/// Gauss IOD: convergence tolerance [AU].
inline constexpr double GAUSS_TOLERANCE_AU = 1e-8;
/// Gauss IOD: largest separation between the observations [days].
inline constexpr double GAUSS_MAX_SEPARATION_DAYS = 60.0;

/// Gooding IOD: maximum iterations.
inline constexpr int GOODING_MAX_ITERATIONS = 80;
/// Gooding IOD: convergence tolerance [rad].
inline constexpr double GOODING_TOLERANCE_RAD = 1e-7;

/// Least squares: convergence tolerance.
inline constexpr double LSQ_TOLERANCE = 1e-6;
/// Least squares: maximum iterations.
inline constexpr int LSQ_MAX_ITERATIONS = 10;
/// Residuals: default outlier threshold [sigma].
inline constexpr double RESIDUAL_OUTLIER_SIGMA = 3.0;

/// Least squares: outlier rejection threshold [sigma].
inline constexpr double LSQ_OUTLIER_SIGMA = 3.0;

/// Step of the numerical differentiation of the STM [AU] (OrbFit default).
inline constexpr double STM_DIFFERENTIATION_STEP_AU = 1e-7;

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_OD_DEFAULTS_HPP
