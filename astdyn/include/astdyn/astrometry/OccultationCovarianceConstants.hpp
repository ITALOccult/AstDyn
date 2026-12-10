#ifndef ASTDYN_ASTROMETRY_OCCULTATION_COVARIANCE_CONSTANTS_HPP
#define ASTDYN_ASTROMETRY_OCCULTATION_COVARIANCE_CONSTANTS_HPP

// Values only, no functions.

namespace astdyn::astrometry::occultation_covariance {

/// |pole x s| below this: pole parallel to the line of sight.
constexpr double PARALLEL_POLE_TOLERANCE = 1e-12;
/// Radial coefficient of d2 rho_hat / dr dr (3 u_i u_j u_k).
constexpr double LOS_HESSIAN_RADIAL = 3.0;

}  // namespace astdyn::astrometry::occultation_covariance

#endif  // ASTDYN_ASTROMETRY_OCCULTATION_COVARIANCE_CONSTANTS_HPP
