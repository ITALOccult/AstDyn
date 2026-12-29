/**
 * @file GroupWeightingConstants.hpp
 * @brief Thresholds of the group weighting (Vavilov 2026, Carpino 2003).
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_GROUP_WEIGHTING_CONSTANTS_HPP
#define ASTDYN_ORBIT_DETERMINATION_GROUP_WEIGHTING_CONSTANTS_HPP

namespace astdyn::orbit_determination::group_weighting {

/// Fewer observations than this give no reliable scatter: the group joins
/// its station's other years, and below it again keeps its sigmas.
inline constexpr int MIN_GROUP_OBSERVATIONS = 30;
/// A pause longer than this ends a TESS sector (the sectors last ~27 days,
/// an asteroid crosses a camera in a few).
inline constexpr double SECTOR_GAP_DAYS = 5.0;
/// Station whose observations are grouped by sector instead of by year.
inline constexpr const char* TESS_STATION = "C57";
/// A sector mean this many standard errors from zero is a bias.
inline constexpr double BIAS_SIGNIFICANCE = 3.0;
/// Carpino et al. (2003): an observation with chi-square over 8 is
/// rejected, a rejected one under 7 comes back.
inline constexpr double CARPINO_REJECT_CHI2 = 8.0;
inline constexpr double CARPINO_RECOVER_CHI2 = 7.0;
/// Each observation gives two equations, RA and Dec.
inline constexpr int EQUATIONS_PER_OBSERVATION = 2;
/// Prior on the bias of a TESS sector [arcsec]: a bias passes only where
/// the data ask for it, and cannot take up an error of the orbit.
inline constexpr double BIAS_PRIOR_SIGMA_ARCSEC = 0.2;
/// Significant digits of K and b in the log.
inline constexpr int LOG_DIGITS = 3;
/// Bias parameters of a sector: RA and Dec.
inline constexpr int BIAS_PARAMETERS_PER_GROUP = 2;
/// With fewer groups the spread of the jackknife solutions does not fill
/// the six dimensions of the state: the covariance stays the formal one.
inline constexpr int MIN_JACKKNIFE_GROUPS = 10;

/// Least part of a direction left to the other groups in the CR2 covariance:
/// a group that fixes a direction alone has no residual to scale there.
inline constexpr double MIN_FREE_FRACTION = 1e-6;

}  // namespace astdyn::orbit_determination::group_weighting

#endif  // ASTDYN_ORBIT_DETERMINATION_GROUP_WEIGHTING_CONSTANTS_HPP
