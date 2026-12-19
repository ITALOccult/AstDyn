#ifndef ASTDYN_SRC_ASTROMETRY_OCCULTATION_STAR_ERRORS_HPP
#define ASTDYN_SRC_ASTROMETRY_OCCULTATION_STAR_ERRORS_HPP

/**
 * @file OccultationStarErrors.hpp
 * @brief The occulted star's own contribution to the plane-of-sky
 *        uncertainty (Eq. 17 of SCOPE; internal to OccultationLogic).
 */

#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/star/StarOptions.hpp"
#include "astdyn/time/epoch.hpp"

#include <Eigen/Dense>
#include <optional>

namespace astdyn::astrometry::occultation {

/// @p star with its Gaia formal errors and correlations: the local
/// catalogue carries geometry only, so they are fetched by source_id (cached
/// locally) when the star has none.
[[nodiscard]] catalog::Star with_formal_errors(const catalog::Star& star);

/**
 * @brief Covariance of the star's place at `t`, in (alpha*, delta), rad^2.
 *
 * The local catalogue carries geometry only: when the formal errors are
 * absent they are fetched by source_id (cached locally). A 2-parameter
 * solution has no proper motion and gives nothing: the star's contribution
 * is then unknown, not zero, and is left out rather than approximated,
 * unless the options inflate the star's errors (star::StarQuality.hpp).
 */
[[nodiscard]] std::optional<Eigen::Matrix2d> star_covariance(
    const catalog::Star& star, time::EpochTDB t,
    const star::StarAnalysisOptions& options);

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_STAR_ERRORS_HPP
