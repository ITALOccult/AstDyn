/**
 * @file ResidualAnalysisFormat.hpp
 * @brief Column layout of the residual report (constants only).
 */
#ifndef ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUAL_ANALYSIS_FORMAT_HPP
#define ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUAL_ANALYSIS_FORMAT_HPP

namespace astdyn::orbit_determination::residual_report {

/// Decimals of the residuals and of the RMS [arcsec].
inline constexpr int DECIMALS = 3;
/// Width of the observation index column.
inline constexpr int INDEX_WIDTH = 3;
/// Width of each residual column.
inline constexpr int RESIDUAL_WIDTH = 8;
/// Mean position error of the summary when no true orbit is known [km].
inline constexpr double NO_TRUTH_KM = -1.0;

}  // namespace astdyn::orbit_determination::residual_report

#endif  // ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUAL_ANALYSIS_FORMAT_HPP
