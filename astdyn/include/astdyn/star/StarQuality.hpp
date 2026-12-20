/**
 * @file StarQuality.hpp
 * @brief How far the Gaia DR3 astrometry of a star can be trusted, and the
 * error inflation given to the stars that cannot.
 */

#ifndef ASTDYN_STAR_STAR_QUALITY_HPP
#define ASTDYN_STAR_STAR_QUALITY_HPP

#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/star/StarOptions.hpp"

#include <Eigen/Dense>
#include <optional>
#include <string>
#include <vector>

namespace astdyn::star {

/// Three levels; the thresholds are in StarAnalysisConstants.hpp and are
/// repeated in the reasons.
enum class QualityVerdict { good, caution, unreliable };

/// The verdict and every reason for it, e.g. "RUWE 1.83 >= 1.4".
struct QualityReport {
    QualityVerdict verdict = QualityVerdict::good;
    std::vector<std::string> reasons;
};

/**
 * @brief Judges the star from RUWE, astrometric excess noise, the number of
 * solved parameters, duplicated_source and non_single_star.
 *
 * unreliable: RUWE >= 1.4 or a position-only (2-parameter) solution.
 * caution: RUWE >= 1.2, excess noise >= 1 mas, a duplicated source, a star
 * in the DR3 non-single-star tables, or no quality data at all.
 */
[[nodiscard]] QualityReport star_quality(const catalog::Star& star);

/// "good", "caution" or "unreliable".
[[nodiscard]] std::string name_of(QualityVerdict verdict);

/**
 * @brief El-Badry, Rix & Heintz 2021 (MNRAS 506, 2269, Eq. 16): factor by
 * which Gaia EDR3 underestimates its astrometric errors, as a function of G.
 *
 * Fitted for 7 < G < 21; outside, the value at the nearest limit. A lower
 * limit for stars with poor fits (the paper's own caution).
 */
[[nodiscard]] double gaia_error_inflation_factor(double g_mag);

/// Whether the options inflate the errors of @p star: all stars with
/// gaia_error_inflation, the unreliable ones with inflate_unreliable.
[[nodiscard]] bool is_error_inflated(const catalog::Star& star,
                                     const StarAnalysisOptions& options);

/**
 * @brief The star's place covariance (rad^2) the prediction uses.
 *
 * @p gaia is the Gaia covariance propagated to the event (none for a
 * position-only solution). When the star's errors are not inflated it is
 * returned untouched; otherwise it is multiplied by f(G)^2, and a
 * position-only star gets its catalogue position errors times f(G): a lower
 * bound, its motion being unknown.
 */
[[nodiscard]] std::optional<Eigen::Matrix2d> prediction_star_covariance(
    const std::optional<Eigen::Matrix2d>& gaia, const catalog::Star& star,
    const StarAnalysisOptions& options);

}  // namespace astdyn::star

#endif  // ASTDYN_STAR_STAR_QUALITY_HPP
