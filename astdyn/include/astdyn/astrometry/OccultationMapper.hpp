/**
 * @file OccultationMapper.hpp
 * @brief Geography mapping and visualization for stellar occultations.
 */

#ifndef ASTDYN_ASTROMETRY_OCCULTATION_MAPPER_HPP
#define ASTDYN_ASTROMETRY_OCCULTATION_MAPPER_HPP

#include "astdyn/astrometry/OccultationLogic.hpp"
#include <Eigen/Dense>
#include <functional>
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

/// Centre line and limits of a shadow on the ground.
struct ShadowLimitLines {
    std::vector<GeoPoint> center_line;   ///< Path of the shadow center
    std::vector<GeoPoint> shadow_north;  ///< Northern shadow boundary
    std::vector<GeoPoint> shadow_south;  ///< Southern shadow boundary
    std::vector<GeoPoint>
        sigma1_north;  ///< Northern 1-sigma boundary (shadow + uncertainty)
    std::vector<GeoPoint>
        sigma1_south;  ///< Southern 1-sigma boundary (shadow + uncertainty)
};

/**
 * @brief Representation of a predicted occultation path on a map.
 */
struct OccultationPath : ShadowLimitLines {
    std::vector<TimeMarker> markers;  ///< Time markers (TCA, +/- sigma)
    physics::Distance shadow_width;   ///< Width of the asteroid shadow
    /// Instant of closest approach: the day/night terminator of the map is
    /// drawn for it (it was a fixed date, 2026-03-28, on every map).
    std::optional<time::EpochTDB> tca;
    /// Source and credits, written to the KML; empty: nothing is written.
    std::string description = {};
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

/// A displacement on the fundamental plane.
struct PlaneOffset {
    physics::Distance xi;
    physics::Distance eta;
};

/// Limits of a shadow that is not a circle, from its centre: the edge points
/// to the left and right of the motion, and the unit vector to the left.
struct ShadowLimits {
    PlaneOffset left;
    PlaneOffset right;
    Eigen::Vector2d left_normal;
};

/// The limits at an instant, given as time from the closest approach.
using ShadowLimitsAt =
    std::function<ShadowLimits(const time::TimeDuration& dt_from_ca)>;

/// What compute_path needs besides the Besselian elements.
struct PathRequest {
    SkyDirection star;                    ///< catalogue place of the star
    physics::Distance asteroid_diameter;  ///< width of the nominal shadow
    time::EpochUTC tca_utc;               ///< labels of the time markers
    /// Length of path to generate, centred on the closest approach.
    time::TimeDuration duration = time::TimeDuration::from_seconds(3600.0);
    /// Limits of a real silhouette; empty: a circle of asteroid_diameter.
    ShadowLimitsAt limits_at = {};
};

/// Paths drawn on a global map, with their legend labels and colours.
/// Missing labels and colours get defaults.
struct MapLayers {
    std::vector<OccultationPath> paths;
    std::vector<std::string> labels;
    std::vector<std::string> colors;
};

/// Centre and zoom of a global map.
struct GlobalMapView {
    Angle center_lat = Angle::from_deg(0.0);
    Angle center_lon = Angle::from_deg(0.0);
    double zoom = 1.0;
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
     * @param request Star, diameter, closest approach and length of path.
     * @return Full path data.
     */
    static OccultationPath compute_path(const OccultationParameters& params,
                                        const PathRequest& request);

    /**
     * @brief Generates an SVG map representation.
     * @param path Calculated path data.
     * @param filename Output path.
     */
    static void export_svg(const OccultationPath& path,
                           const std::string& filename);

    /**
     * @brief Generates a comparison SVG with two paths, centred on the
     * second one.
     */
    static void export_comparison_svg(const OccultationPath& first,
                                      const OccultationPath& second,
                                      const std::string& filename);

    /**
     * @brief Generates a global SVG map with world background and multiple
     * paths.
     * @return false when the file could not be written.
     */
    static bool export_global_svg(
        const MapLayers& layers, const std::string& filename,
        std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem,
        const GlobalMapView& view = GlobalMapView{});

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
        const OccultationParameters& params, const SkyDirection& star,
        std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem,
        const VisibilityLimits& limits = VisibilityLimits{});
};

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_OCCULTATION_MAPPER_HPP
