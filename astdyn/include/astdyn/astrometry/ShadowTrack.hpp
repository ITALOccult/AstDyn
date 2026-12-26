/**
 * @file ShadowTrack.hpp
 * @brief From an offset across the shadow track to places on the ground, and
 *        back, starting from the Besselian elements of an event.
 *
 * The elements are those of the occelmnt format, as ioccultcalc writes them:
 * cubic motion of the shadow axis on the fundamental plane of date, in Earth
 * equatorial radii and hours from a reference UT, and the apparent place of
 * the star. Offsets are in km, positive to the left of the shadow motion.
 */
#ifndef ASTDYN_ASTROMETRY_SHADOW_TRACK_HPP
#define ASTDYN_ASTROMETRY_SHADOW_TRACK_HPP

#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/time/epoch.hpp"

#include <Eigen/Dense>
#include <optional>

namespace astdyn::astrometry::shadow_track {

/// Cubic motion of the shadow axis: value, rate and higher coefficients, each
/// a pair (x, y) in Earth radii and powers of an hour.
struct BesselianMotion {
    Eigen::Vector2d position = Eigen::Vector2d::Zero();
    Eigen::Vector2d rate = Eigen::Vector2d::Zero();
    Eigen::Vector2d second = Eigen::Vector2d::Zero();
    Eigen::Vector2d third = Eigen::Vector2d::Zero();
};

struct BesselianElements {
    time::EpochUTC reference;
    BesselianMotion motion;
    Angle star_ra_of_date;   ///< apparent, true equator and equinox of date
    Angle star_dec_of_date;  ///< apparent
};

/// A place on the ground; the height is above the ellipsoid.
struct Site {
    Angle latitude;  ///< geodetic
    Angle longitude;
    double height_m = 0.0;
};

/// The shadow passing over a site.
struct SitePass {
    double cross_track_km = 0.0;  ///< of the site from the central line
    double hours = 0.0;           ///< from the reference time
    double star_altitude_deg = 0.0;
};

/// A line parallel to the central one, on ground at a given height.
struct TrackLine {
    double cross_track_km = 0.0;
    double height_m = 0.0;
};

/// Where and when a line crosses a meridian.
struct MeridianCrossing {
    Site site;
    double hours = 0.0;
};

/** @brief Motion of the shadow axis and of a site on the fundamental plane. */
class ShadowAxisMotion {
public:
    explicit ShadowAxisMotion(const BesselianElements& elements);

protected:
    [[nodiscard]] time::EpochUTC epoch_at(double hours) const;
    /// Shadow axis on the fundamental plane of date [km].
    [[nodiscard]] Eigen::Vector2d axis_km(double hours) const;
    /// Unit vector to the left of the shadow motion, on the same plane.
    [[nodiscard]] Eigen::Vector2d left_of_motion(double hours) const;
    /// Site relative to the shadow axis, on the plane of date [km].
    [[nodiscard]] Eigen::Vector2d site_offset_km(const Site& site,
                                                 double hours) const;

    BesselianElements elements_;
    Eigen::Vector3d star_icrf_;      ///< apparent direction, GCRF axes
    Eigen::Matrix2d plane_to_date_;  ///< (xi, eta) of J2000 to of date
};

/// Geometry of one event on the ground.
class ShadowTrack : public ShadowAxisMotion {
public:
    using ShadowAxisMotion::ShadowAxisMotion;

    /// Place of @p line at @p hours from the reference; nothing off the Earth.
    [[nodiscard]] std::optional<Site> ground_point(const TrackLine& line,
                                                   double hours) const;

    /// Where @p line crosses the meridian @p longitude within three hours of
    /// the reference; nothing when it does not.
    [[nodiscard]] std::optional<MeridianCrossing> crossing(
        const TrackLine& line, Angle longitude) const;

    /// Closest approach of the shadow axis to @p site. The star altitude
    /// tells whether the event is above the horizon there.
    [[nodiscard]] SitePass site_pass(const Site& site) const;

private:
    /// Longitude of @p line minus @p longitude, in (-180, 180] degrees.
    [[nodiscard]] std::optional<double> longitude_gap_deg(const TrackLine& line,
                                                          Angle longitude,
                                                          double hours) const;
};

}  // namespace astdyn::astrometry::shadow_track

#endif  // ASTDYN_ASTROMETRY_SHADOW_TRACK_HPP
