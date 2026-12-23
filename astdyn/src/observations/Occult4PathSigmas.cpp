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

Eigen::Matrix2d path_covariance_mas2(const PathEllipse& ellipse,
                                     const Eigen::Vector2d& star_mas,
                                     double floor_mas) {
    const Eigen::Vector2d across(std::sin(ellipse.angle_rad),
                                 std::cos(ellipse.angle_rad));
    const Eigen::Vector2d along(across.y(), -across.x());
    const double along_floored = std::max(ellipse.along_mas, floor_mas);
    const double across_floored = std::max(ellipse.across_mas, floor_mas);
    Eigen::Matrix2d covariance = star_mas.cwiseAbs2().asDiagonal();
    covariance += along_floored * along_floored * along * along.transpose();
    covariance += across_floored * across_floored * across * across.transpose();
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
