/**
 * @file StellarCovarianceConstants.hpp
 * @brief Units and epoch of the Gaia stellar covariance (constants only).
 */
#ifndef ASTDYN_ASTROMETRY_STELLAR_COVARIANCE_CONSTANTS_HPP
#define ASTDYN_ASTROMETRY_STELLAR_COVARIANCE_CONSTANTS_HPP

namespace astdyn::astrometry {

/// Milliarcsecond in radians.
inline constexpr double kMasToRad = 4.84813681109536e-9;
/// Gaia DR3 reference epoch, Julian year.
inline constexpr double kGaiaDR3RefEpoch = 2016.0;

/// Index of each parameter of the Gaia five-parameter solution.
inline constexpr int IDX_RA = 0;
inline constexpr int IDX_DEC = 1;
inline constexpr int IDX_PARALLAX = 2;
inline constexpr int IDX_PMRA = 3;
inline constexpr int IDX_PMDEC = 4;

/// Correlation coefficients of the five-parameter solution.
inline constexpr int GAIA_CORRELATIONS = 10;

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_STELLAR_COVARIANCE_CONSTANTS_HPP
