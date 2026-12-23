#pragma once
/// Covariance of an occultation from its ellipse along and across the path.

#include <Eigen/Dense>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations::occult4 {

/// 1-sigma ellipse of <MainAtConjunction>; the angle is the position angle of
/// its across-path axis.
struct PathEllipse {
    double along_mas;
    double across_mas;
    double angle_rad;
};

[[nodiscard]] bool is_measured(const PathEllipse& ellipse);

/// Covariance along RA and Dec of @p ellipse, each axis at least
/// @p floor_mas, and of the star (its RA and Dec sigmas).
[[nodiscard]] Eigen::Matrix2d path_covariance_mas2(
    const PathEllipse& ellipse, const Eigen::Vector2d& star_mas,
    double floor_mas);

void set_covariance(OpticalObservation& obs,
                    const Eigen::Matrix2d& covariance_mas2);

}  // namespace astdyn::observations::occult4
