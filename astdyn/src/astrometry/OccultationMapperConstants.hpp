#pragma once
/// Fixed choices of the occultation maps: path sampling, Earth rotation,
/// low-precision Sun, and the layout of the SVG maps.

namespace astdyn::astrometry::map_geometry {

/// Points of each path line across the requested duration.
inline constexpr int PATH_STEPS = 600;
inline constexpr double HALF = 0.5;
/// 3! in the cubic term of the shadow-axis polynomial.
inline constexpr double CUBIC_TERM_DIVISOR = 6.0;

/// Earth Rotation Angle, IERS Conventions 2010 eq. 5.15.
inline constexpr double ERA_AT_J2000_TURNS = 0.7790572732640;
inline constexpr double ERA_TURNS_PER_UT1_DAY = 1.00273781191135448;

/// A time marker every whole minute, and one at the closest approach.
inline constexpr int MARKER_INTERVAL_S = 60;
inline constexpr double CLOSEST_APPROACH_TOLERANCE_S = 1e-3;
inline constexpr double HOURS_PER_DAY = 24.0;
inline constexpr double MINUTES_PER_DAY = 1440.0;
inline constexpr int HOURS_PER_CLOCK = 24;
inline constexpr int MINUTES_PER_HOUR = 60;

}  // namespace astdyn::astrometry::map_geometry

namespace astdyn::astrometry::sunlight {

/// Low-precision Sun of the Astronomical Almanac (about 0.01 deg).
inline constexpr double MEAN_LONGITUDE_DEG = 280.460;
inline constexpr double MEAN_LONGITUDE_RATE_DEG_DAY = 0.9856474;
inline constexpr double MEAN_ANOMALY_DEG = 357.528;
inline constexpr double MEAN_ANOMALY_RATE_DEG_DAY = 0.9856003;
inline constexpr double EQUATION_OF_CENTRE_1_DEG = 1.915;
inline constexpr double EQUATION_OF_CENTRE_2_DEG = 0.020;
inline constexpr double OBLIQUITY_DEG = 23.439;
inline constexpr double OBLIQUITY_RATE_DEG_DAY = 0.0000004;

/// The terminator is sampled every degree of latitude.
inline constexpr int SOUTH_POLE_LAT_DEG = -90;
inline constexpr int NORTH_POLE_LAT_DEG = 90;
/// Points closer than this in longitude are ordered by latitude.
inline constexpr double SAME_LONGITUDE_DEG = 0.1;

}  // namespace astdyn::astrometry::sunlight

namespace astdyn::astrometry::local_svg {

/// Single-path map: 800x600, 50 px per degree.
inline constexpr double PATH_PX_PER_DEG = 50.0;
inline constexpr double PATH_CENTRE_X = 400.0;
inline constexpr double PATH_CENTRE_Y = 300.0;

/// Comparison map: 800x800, 40 px per degree, graticule every degree.
inline constexpr double COMPARISON_PX_PER_DEG = 40.0;
inline constexpr double COMPARISON_CENTRE = 400.0;
inline constexpr int GRATICULE_HALF_SPAN_DEG = 10;

}  // namespace astdyn::astrometry::local_svg

namespace astdyn::astrometry::global_svg {

/// The world is drawn at 10 SVG units per degree.
inline constexpr double UNITS_PER_DEG = 10.0;
inline constexpr double WORLD_WIDTH = 3600.0;
inline constexpr double WORLD_HEIGHT = 1800.0;
/// Half the view height in degrees is the view height over 20 units.
inline constexpr double HALF_HEIGHT_UNITS_PER_DEG = 20.0;
inline constexpr double POLE_LAT_DEG = 90.0;
inline constexpr double GLOW_BLUR = 8.0;

inline constexpr int GRATICULE_STEP_DEG = 15;
inline constexpr int GRATICULE_MAX_LAT_DEG = 90;
inline constexpr int GRATICULE_MAX_LON_DEG = 180;
inline constexpr double GRATICULE_WIDTH = 0.8;
inline constexpr double GRATICULE_DASH = 15.0;
inline constexpr double GRATICULE_GAP = 10.0;

inline constexpr double COAST_WIDTH = 0.6;
inline constexpr double BORDER_WIDTH = 0.4;
inline constexpr double BORDER_DASH = 2.0;

inline constexpr double CITY_RADIUS = 4.0;
inline constexpr double CITY_LABEL_DX = 12.0;
inline constexpr double CITY_LABEL_DY = 4.0;
inline constexpr double CITY_FONT_SIZE = 18.0;
inline constexpr double CITY_HALO_WIDTH = 3.0;

inline constexpr double TERMINATOR_WIDTH = 6.0;
inline constexpr double TERMINATOR_DASH = 20.0;
inline constexpr double TERMINATOR_GAP = 15.0;

/// Two consecutive track points this far apart in longitude are not joined:
/// the track crossed the antimeridian, or passed near a pole where longitude
/// sweeps half the globe in a few km. Joined, they drew lines across the map.
inline constexpr double MAX_LON_STEP_DEG = 90.0;

inline constexpr double SIGMA_LINE_WIDTH = 3.0;
inline constexpr double SIGMA_LINE_OPACITY = 0.4;
inline constexpr double SHADOW_LINE_WIDTH = 6.0;
inline constexpr double SHADOW_LINE_OPACITY = 0.3;
inline constexpr double CENTRE_LINE_WIDTH = 5.0;
inline constexpr double CENTRE_LINE_OPACITY = 1.0;
inline constexpr double LINE_DASH = 20.0;

inline constexpr double MARKER_RADIUS = 8.0;
inline constexpr double MARKER_LABEL_DX = 15.0;
inline constexpr double MARKER_LABEL_DY = 5.0;
inline constexpr double MARKER_FONT_SIZE = 25.0;
inline constexpr double MARKER_HALO_WIDTH = 5.0;

}  // namespace astdyn::astrometry::global_svg

namespace astdyn::astrometry::global_svg::legend {

/// Legend box, in units of 1/zoom from the top-left corner of the view.
inline constexpr double MARGIN = 50.0;
inline constexpr double BOX_WIDTH = 850.0;
inline constexpr double BOX_HEIGHT = 200.0;
inline constexpr double BOX_RADIUS = 25.0;
inline constexpr double TEXT_X = 40.0;
inline constexpr double TITLE_Y = 65.0;
inline constexpr double TITLE_SIZE = 65.0;
inline constexpr double SUBTITLE_Y = 130.0;
inline constexpr double SUBTITLE_SIZE = 42.0;

/// One legend row per path.
inline constexpr double FIRST_ROW_Y = 220.0;
inline constexpr double ROW_HEIGHT = 110.0;
inline constexpr double SWATCH_TOP = 30.0;
inline constexpr double SWATCH_SIZE = 45.0;
inline constexpr double SWATCH_RADIUS = 8.0;
inline constexpr double LABEL_X = 65.0;
inline constexpr double LABEL_DY = 10.0;
inline constexpr double LABEL_SIZE = 38.0;
inline constexpr double BAND_TOP = 25.0;
inline constexpr double BAND_HEIGHT = 15.0;
inline constexpr double BAND_RADIUS = 4.0;
inline constexpr double BAND_STROKE = 1.0;
inline constexpr double BAND_DASH = 5.0;
inline constexpr double BAND_GAP = 3.0;
inline constexpr double NOTE_DY = 40.0;
inline constexpr double NOTE_SIZE = 30.0;

}  // namespace astdyn::astrometry::global_svg::legend

namespace astdyn::astrometry::map_kml {

/// Decimals of the KML coordinates from the centre line on (0.1 m).
inline constexpr int COORDINATE_DECIMALS = 6;

}  // namespace astdyn::astrometry::map_kml
