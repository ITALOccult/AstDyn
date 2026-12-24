#pragma once
/// Shadow path on the Earth: from the Besselian elements to geodetic points.

#include "astdyn/astrometry/OccultationMapper.hpp"

#include <optional>

namespace astdyn::astrometry::map_geometry {

/// A point of the shadow axis: time from the closest approach and offset
/// perpendicular to the track (positive to the left of the motion).
struct AxisOffset {
    time::TimeDuration dt_from_ca;
    physics::Distance offset_perp;
};

/// Earth Rotation Angle in [0, 2 pi) at a UTC MJD (DUT1 applied).
double earth_rotation_angle_rad(double mjd_utc);

/// Where the shadow axis, displaced by @p offset, meets the WGS84
/// ellipsoid; nullopt when it misses the Earth.
std::optional<GeoPoint> geopoint_at(const OccultationParameters& params,
                                    const SkyDirection& star,
                                    const AxisOffset& offset);

/// The same for a displacement given on the plane.
std::optional<GeoPoint> displaced_geopoint_at(
    const OccultationParameters& params, const SkyDirection& star,
    const time::TimeDuration& dt_from_ca, const PlaneOffset& displacement);

/// Centre line, shadow limits and 1-sigma limits sampled over the request.
OccultationPath traced_path(const OccultationParameters& params,
                            const PathRequest& request);

}  // namespace astdyn::astrometry::map_geometry
