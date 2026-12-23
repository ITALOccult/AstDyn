#pragma once
/**
 * @file Photocentre.hpp
 * @brief Offset of the centre of light of an asteroid from its centre.
 */
#include <Eigen/Dense>

namespace astdyn::astrometry {

/// Photocentre of a sphere that scatters by the Lommel-Seeliger law
/// (dark, singly scattering regolith), in units of radius * sin(phase / 2):
/// 2/3 exactly in the limit of small phase angles, 0.70 at 25 deg. A Lambert
/// sphere has 3/4. Taken from the law, not from residuals.
inline constexpr double LOMMEL_SEELIGER_OFFSET = 2.0 / 3.0;

/**
 * @brief Vector [m] from the centre of a sphere of @p radius_m to its
 *        photocentre, perpendicular to the line of sight and towards the
 *        subsolar point: LOMMEL_SEELIGER_OFFSET * radius * sin(phase / 2).
 * @param object_from_observer_m  observer -> asteroid
 * @param sun_from_observer_m     observer -> Sun
 * @return zero at phase 0, where no direction is defined
 */
[[nodiscard]] Eigen::Vector3d photocentre_offset_m(
    const Eigen::Vector3d& object_from_observer_m,
    const Eigen::Vector3d& sun_from_observer_m, double radius_m);

}  // namespace astdyn::astrometry
