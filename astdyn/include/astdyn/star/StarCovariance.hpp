/**
 * @file StarCovariance.hpp
 * @brief Covariances of a Gaia DR3 star: of the catalogue parameters and of
 * the place propagated to an epoch.
 */

#ifndef ASTDYN_STAR_STAR_COVARIANCE_HPP
#define ASTDYN_STAR_STAR_COVARIANCE_HPP

#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/star/StarAnalysisConstants.hpp"

#include <Eigen/Dense>
#include <optional>

namespace astdyn::star {

/// Covariance of (alpha*, delta, parallax, pmra*, pmdec, radial velocity)
/// in mas, mas/yr and km/s, from the errors and the ten correlations. A
/// position-only solution keeps the two position variances; an unknown
/// radial velocity has variance 0.
using CatalogCovariance = Eigen::Matrix<double, CATALOG_PLACE_PARAMETERS,
                                        CATALOG_PLACE_PARAMETERS>;
[[nodiscard]] CatalogCovariance catalog_covariance(const catalog::Star& star);

/**
 * @brief Covariance (rad^2) of the place @p years_since_2016 after Gaia's
 * epoch, in (alpha*, delta) (Eq. 17 of SCOPE).
 *
 * Nothing for a solution without parallax and proper motion: its
 * contribution is unknown, not zero.
 */
[[nodiscard]] std::optional<Eigen::Matrix2d> gaia_place_covariance(
    const catalog::Star& star, double years_since_2016);

}  // namespace astdyn::star

#endif  // ASTDYN_STAR_STAR_COVARIANCE_HPP
