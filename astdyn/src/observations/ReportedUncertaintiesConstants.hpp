#pragma once
/// Layout of the .rms file of the uncertainties reported in ADES.

namespace astdyn::observations::reported {

/// 1e-7 day (9 ms) keeps the ADES time well inside the match window; 1e-4"
/// is below any reported uncertainty.
constexpr int MJD_DECIMALS = 7;
constexpr int ARCSEC_DECIMALS = 4;

}  // namespace astdyn::observations::reported
