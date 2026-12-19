/**
 * @file StarAnalysisConstants.hpp
 * @brief Thresholds and published coefficients of the star analysis.
 */

#ifndef ASTDYN_STAR_STAR_ANALYSIS_CONSTANTS_HPP
#define ASTDYN_STAR_STAR_ANALYSIS_CONSTANTS_HPP

namespace astdyn::star {

// ---- Quality verdict
/// Gaia DR3 documentation (Lindegren et al. 2021): above this RUWE the
/// single-star astrometric model does not fit the observations.
inline constexpr double RUWE_UNRELIABLE = 1.4;
/// Between this and RUWE_UNRELIABLE the fit is acceptable but worse than
/// most stars of the same magnitude.
inline constexpr double RUWE_CAUTION = 1.2;
/// Astrometric excess noise [mas] worth a warning.
inline constexpr double EXCESS_NOISE_CAUTION_MAS = 1.0;
/// Gaia's astrometric_params_solved is a bitmask of the solved parameters:
/// 3 (α, δ) for a position-only solution, no parallax and no motion; 31
/// for 5 parameters, 95 for 6. Some sources give the count, 2.
inline constexpr int POSITION_ONLY_SOLUTION_CODE = 3;
inline constexpr int POSITION_ONLY_PARAMETERS = 2;
/// Codes (or counts) of full solutions are at least 5.
inline constexpr int FULL_SOLUTION_PARAMETERS = 5;

// ---- El-Badry, Rix & Heintz 2021, MNRAS 506, 2269, Eq. 16
/// f(G) = A exp(-(G - G0)^2 / b^2) + p0 + p1 G + p2 G^2, for 7 < G < 21.
inline constexpr double INFLATION_PEAK = 0.21;
inline constexpr double INFLATION_PEAK_MAG = 12.65;
inline constexpr double INFLATION_PEAK_WIDTH_MAG = 0.90;
inline constexpr double INFLATION_P0 = 1.141;
inline constexpr double INFLATION_P1 = 0.0040;
inline constexpr double INFLATION_P2 = -0.00062;
inline constexpr double INFLATION_BRIGHT_LIMIT_MAG = 7.0;
inline constexpr double INFLATION_FAINT_LIMIT_MAG = 21.0;

// ---- Share of the star's solar deflection in OccultWatcher's J2000 star
/// Least squares of OWC J2000 minus Gaia DR3 propagated on 93 OWC events of
/// 1 December 2026 (H. Pavlov, JPL orbits): 0.465 for G < 10, 0.475 for
/// 10 <= G < 13, 0.251 for G >= 13. Empirical, for comparisons only.
inline constexpr double OWC_DEFLECTION_SHARE_BRIGHT = 0.47;
inline constexpr double OWC_DEFLECTION_SHARE_FAINT = 0.25;
inline constexpr double OWC_BRIGHT_LIMIT_MAG = 13.0;

// ---- Units
/// Milliarcseconds in one degree.
inline constexpr double MAS_PER_DEG = 3600000.0;
/// Milliarcseconds in one radian.
inline constexpr double MAS_PER_RAD = 206264806.24709636;
/// One AU per Julian year in km/s.
inline constexpr double KM_S_PER_AU_YR = 4.740470463533348;
/// Gaia DR3 reference epoch, Julian year.
inline constexpr double GAIA_DR3_EPOCH_JYEAR = 2016.0;
/// MJD (TDB) of Gaia DR3's reference epoch J2016.0.
inline constexpr double GAIA_DR3_EPOCH_MJD = 57388.5;
/// Parameters of the catalogue place: 5 astrometric plus radial velocity.
inline constexpr int CATALOG_PLACE_PARAMETERS = 6;
/// Index of the radial velocity in the catalogue covariance.
inline constexpr int RADIAL_VELOCITY_INDEX = 5;

// ---- Other catalogues (Gaia archive copies and DR3 cross-matches)
/// Hipparcos-2 (van Leeuwen 2007) positions are at epoch J1991.25.
inline constexpr double HIPPARCOS_EPOCH_JYEAR = 1991.25;
/// Tycho-2 mean positions are at epoch J2000.0.
inline constexpr double TYCHO2_EPOCH_JYEAR = 2000.0;

/// Decimals of the text report: 1e-9 deg (3.6 µas) and 1e-3 mas.
inline constexpr int TEXT_DEGREE_DIGITS = 9;
inline constexpr int TEXT_MAS_DIGITS = 3;

}  // namespace astdyn::star

#endif  // ASTDYN_STAR_STAR_ANALYSIS_CONSTANTS_HPP
