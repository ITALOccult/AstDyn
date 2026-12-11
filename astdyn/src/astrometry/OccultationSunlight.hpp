#pragma once
/// Sun and star altitudes along a shadow path, and the day/night terminator.

#include "astdyn/astrometry/OccultationMapper.hpp"

#include <Eigen/Core>
#include <memory>
#include <vector>

namespace astdyn::astrometry::sunlight {

using PlanetaryEphemerisPtr =
    std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris>;

/// Unit vector of a longitude and latitude, radians.
Eigen::Vector3d unit_vector(double lon_rad, double lat_rad);

/// Altitude above the horizon of @p direction seen from @p zenith.
double altitude_deg(const Eigen::Vector3d& zenith,
                    const Eigen::Vector3d& direction);

/// Geocentric direction of the Sun: from @p ephem, or from the
/// Astronomical Almanac formula when it is null.
Eigen::Vector3d sun_direction(const PlanetaryEphemerisPtr& ephem,
                              const time::EpochTDB& t);

/// Day/night terminator at @p t, western branch then eastern.
std::vector<GeoPoint> terminator_points(const time::EpochTDB& t,
                                        const PlanetaryEphemerisPtr& ephem);

/// The darkest point of the centre line with the star high enough.
PathVisibility darkest_visible_point(const OccultationParameters& params,
                                     const SkyDirection& star,
                                     const PlanetaryEphemerisPtr& ephem,
                                     const VisibilityLimits& limits);

}  // namespace astdyn::astrometry::sunlight
