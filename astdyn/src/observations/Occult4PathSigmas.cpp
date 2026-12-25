/**
 * @file Occult4PathSigmas.cpp
 * @brief Covariance of an occultation from its ellipse along and across the
 *        path.
 */
#include "Occult4PathSigmas.hpp"

#include <algorithm>
#include <cmath>

#include "Occult4AstrometryConstants.hpp"

namespace astdyn::observations::occult4 {

bool is_measured(const PathEllipse& ellipse) {
    return ellipse.along_mas > 0.0 && ellipse.across_mas > 0.0;
}

namespace {

/// Covariance of an error of @p sigma along @p direction only.
static Eigen::Matrix2d spread_along(const Eigen::Vector2d& direction,
                                    double sigma) {
    return sigma * sigma * direction * direction.transpose();
}

}  // namespace

Eigen::Matrix2d path_covariance_mas2(const PathEllipse& ellipse,
                                     const Eigen::Vector2d& star_mas,
                                     double floor_mas) {
    const Eigen::Vector2d across(std::sin(ellipse.angle_rad),
                                 std::cos(ellipse.angle_rad));
    const Eigen::Vector2d along(across.y(), -across.x());

    Eigen::Matrix2d covariance = star_mas.cwiseAbs2().asDiagonal();
    covariance += spread_along(along, std::max(ellipse.along_mas, floor_mas));
    covariance += spread_along(across, std::max(ellipse.across_mas, floor_mas));
    return covariance;
}

void set_covariance(OpticalObservation& obs,
                    const Eigen::Matrix2d& covariance_mas2) {
    const Eigen::Matrix2d covariance_arcsec2 =
        covariance_mas2 / (MAS_PER_ARCSEC * MAS_PER_ARCSEC);
    obs.radec_covariance_arcsec2 = covariance_arcsec2;
    obs.sigma_ra =
        astrometry::Angle::from_arcsec(std::sqrt(covariance_arcsec2(0, 0)));
    obs.sigma_dec =
        astrometry::Angle::from_arcsec(std::sqrt(covariance_arcsec2(1, 1)));
}

}  // namespace astdyn::observations::occult4
