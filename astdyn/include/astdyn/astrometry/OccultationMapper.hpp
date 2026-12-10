/**
 * @file OccultationMapper.hpp
 * @brief Geography mapping and visualization for stellar occultations.
 */

#ifndef ASTDYN_ASTROMETRY_OCCULTATION_MAPPER_HPP
#define ASTDYN_ASTROMETRY_OCCULTATION_MAPPER_HPP

#include "astdyn/astrometry/OccultationLogic.hpp"
#include <vector>
#include <string>
#include <optional>

namespace astdyn::astrometry {

/**
 * @brief Point on Earth's surface.
 */
struct GeoPoint {
    Angle lat;  ///< Latitude
    Angle lon;  ///< Longitude
};

struct TimeMarker {
    GeoPoint point;
    std::string label;
};

/**
 * @brief Representation of a predicted occultation path on a map.
 */
struct OccultationPath {
    std::vector<GeoPoint> center_line;   ///< Path of the shadow center
    std::vector<GeoPoint> shadow_north;  ///< Northern shadow boundary
    std::vector<GeoPoint> shadow_south;  ///< Southern shadow boundary
    std::vector<GeoPoint>
        sigma1_north;  ///< Northern 1-sigma boundary (shadow + uncertainty)
    std::vector<GeoPoint>
        sigma1_south;  ///< Southern 1-sigma boundary (shadow + uncertainty)
    std::vector<TimeMarker> markers;  ///< Time markers (TCA, +/- sigma)
    physics::Distance shadow_width;   ///< Width of the asteroid shadow
    /// Instant of closest approach: the day/night terminator of the map is
    /// drawn for it (it was a fixed date, 2026-03-28, on every map).
    std::optional<time::EpochTDB> tca;
};

/// Thresholds for an observable stretch of the path.
struct VisibilityLimits {
    double max_sun_altitude_deg = -12.0;  ///< astronomical twilight or darker
    double min_star_altitude_deg = 10.0;
    double half_window_s = 1800.0;  ///< searched either side of the TCA
    double step_s = 10.0;
};

/// Where the path is darkest with the star above the limit.
struct PathVisibility {
    bool is_observable = false;
    double darkest_sun_altitude_deg =
        90.0;  ///< among points with the star high enough
    double star_altitude_deg = -90.0;  ///< at that point
    std::optional<GeoPoint> darkest_point;
};

/**
 * @brief Generates geographical data and visual files for occultations.
 */
class OccultationMapper {
public:
    /**
     * @brief Computes the geographical path of the shadow.
     *
     * @param params Calculated occultation parameters.
     * @param star_ra Star Right Ascension
     * @param star_dec Star Declination
     * @param asteroid_diameter Nominal diameter for corridor calculation
     * @param tca_utc Time of Closest Approach.
     * @param duration Length of path to generate (default 300s).
     * @return Full path data.
     */
    static OccultationPath compute_path(
        const OccultationParameters& params, const RightAscension& star_ra,
        const Declination& star_dec, const physics::Distance& asteroid_diameter,
        const time::EpochUTC& tca_utc,
        std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem,
        const time::TimeDuration& duration =
            time::TimeDuration::from_seconds(3600.0));

    /**
     * @brief Generates an SVG map representation.
     * @param path Calculated path data.
     * @param filename Output path.
     */
    static void export_svg(const OccultationPath& path,
                           const std::string& filename);

    /**
     * @brief Generates a high-quality comparison SVG with two paths.
     */
    static void export_comparison_svg(const OccultationPath& path1,
                                      const std::string& label1,
                                      const OccultationPath& path2,
                                      const std::string& label2,
                                      const std::string& filename);

    /**
     * @brief Generates a global SVG map with world background and multiple
     * paths.
     * @return false when the file could not be written.
     */
    static bool export_global_svg(
        const std::vector<OccultationPath>& paths,
        const std::vector<std::string>& labels,
        const std::vector<std::string>& colors, const std::string& filename,
        std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem,
        Angle center_lat = Angle::from_deg(0.0),
        Angle center_lon = Angle::from_deg(0.0), double zoom = 1.0);

    /**
     * @brief Generates a KML file for Google Earth.
     * @param path Calculated path data.
     * @param filename Output path.
     */
    static void export_kml(const OccultationPath& path,
                           const std::string& filename);

    /**
     * @brief Generates a KML file with multiple paths (system or comparison).
     * @return false when the file could not be written.
     */
    static bool export_kml(const std::vector<OccultationPath>& paths,
                           const std::vector<std::string>& labels,
                           const std::string& filename);

    /**
     * @brief Is any point of the central line in the dark with the star up?
     *
     * Earth rotation by the ERA only (no precession-nutation): altitudes are
     * good to a few tenths of a degree, enough for a twilight cut. With a
     * null @p ephem the Sun comes from a 0.01-degree analytic formula.
     */
    static PathVisibility assess_visibility(
        const OccultationParameters& params, const RightAscension& star_ra,
        const Declination& star_dec,
        std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem,
        const VisibilityLimits& limits = {});

private:
    // Internal coordinate transformation helpers
    /// Intersects the shadow axis at (xi, eta) with the WGS84 ellipsoid.
    /// Returns geodetic lat/lon, or nullopt if the axis misses the Earth.
    static std::optional<GeoPoint> project_to_earth(
        const physics::Distance& xi, const physics::Distance& eta,
        const RightAscension& ra, const Declination& dec,
        const time::EpochUTC& t);

    /**
     * @brief Computes the points of the day/night terminator.
     */
    static std::vector<GeoPoint> compute_terminator(
        const time::EpochTDB& t,
        std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem);

    // CFIYH Helpers
    static double compute_era(const time::EpochUTC& t);

    static std::optional<GeoPoint> calculate_geopoint_at_epoch(
        const OccultationParameters& params, const RightAscension& star_ra,
        const Declination& star_dec, const time::TimeDuration& dt_from_ca,
        const physics::Distance& offset_perp);

    static void add_time_marker(OccultationPath& path, const GeoPoint& pt,
                                const time::TimeDuration& dt_from_ca,
                                const time::EpochUTC& tca_utc);
};

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_OCCULTATION_MAPPER_HPP
