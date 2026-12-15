#pragma once
/**
 * @file NightWeightingConstants.hpp
 * @brief Values of the night weighting models of the fit.
 */

namespace astdyn::observations::night_weighting {

/// Local solar time of the day boundary used to group a night: noon, so
/// that one night of observing never straddles two groups.
inline constexpr double LOCAL_NOON_DAYS = 0.5;

/// Correlation of the residuals of one night when the station table has no
/// measured value. With it a night is worth at most 1/0.25 = 4 independent
/// observations, the limit of the sqrt(N/4) rule of Veres et al. (2017).
inline constexpr double DEFAULT_CORRELATION = 0.25;

/// Pairs of residuals of the same night needed before a station's measured
/// correlation is trusted.
inline constexpr unsigned MIN_PAIRS = 50;

}  // namespace astdyn::observations::night_weighting
