#pragma once
/// Fixed values of the DAMIT readers and of the silhouette geometry.

#include <array>
#include <cstddef>

namespace astdyn::shape {

// ---- Files ---------------------------------------------------------------
inline constexpr std::size_t VERTICES_PER_FACE = 3;
/// A face of shape.txt may start with its number of vertices.
inline constexpr std::size_t COUNTED_FACE_FIELDS = 4;
inline constexpr double DECIMAL_BASE = 10.0;
/// A version date is YYYY-MM-DD.
inline constexpr std::size_t DATE_LENGTH = 10;
inline constexpr std::size_t DATE_FIRST_DASH = 4;
inline constexpr std::size_t DATE_SECOND_DASH = 7;
inline constexpr std::size_t DATE_MONTH_START = 5;
inline constexpr std::size_t DATE_DAY_START = 8;
inline constexpr std::size_t DATE_FIELD_LENGTH = 2;

// ---- Archive -------------------------------------------------------------
/// DAMIT answers now and then 500 to a request it accepts a second later.
inline constexpr int DOWNLOAD_ATTEMPTS = 4;
inline constexpr long DOWNLOAD_TIMEOUT_S = 120;
/// Pause before every request, so as not to load the DAMIT server.
inline constexpr int REQUEST_PAUSE_MS = 1100;

// ---- Mesh ----------------------------------------------------------------
/// Six times the volume of a tetrahedron is its triple product.
inline constexpr double TETRAHEDRON_DIVISOR = 6.0;
/// The centroid of a tetrahedron is the mean of its four vertices.
inline constexpr double TETRAHEDRON_VERTICES = 4.0;
/// Directions, and lines per direction, of the mean projected area.
inline constexpr int MEAN_AREA_DIRECTIONS = 200;
inline constexpr int MEAN_AREA_LINES = 200;
/// Golden angle: spreads the directions evenly on the sphere [rad].
inline constexpr double GOLDEN_ANGLE_RAD = 2.399963229728653;
/// Beyond this |z| another axis starts the basis of the projection plane.
inline constexpr double NEAR_POLE_Z = 0.9;

// ---- Silhouette ----------------------------------------------------------
inline constexpr double HALF = 0.5;
inline constexpr double QUARTER_TURN_DEG = 90.0;
inline constexpr double FULL_TURN_DEG = 360.0;
inline constexpr double HOURS_PER_DAY = 24.0;
/// Integer grid of the outline: 2^26 steps either side of the centre, a
/// hundredth of a millimetre per kilometre of the body, far from overflow.
inline constexpr double GRID_HALF_SPAN = 67108864.0;

// ---- Motion of the shadow --------------------------------------------------
/// Rotation rate of the Earth (IERS Conventions 2010) [rad/s].
inline constexpr double EARTH_ROTATION_RAD_S = 7.292115e-5;
inline constexpr double EARTH_EQUATORIAL_RADIUS_KM = 6378.137;

// ---- Band ----------------------------------------------------------------
/// Lines on which the longest chord is searched.
inline constexpr int DURATION_SEARCH_LINES = 201;
/// Instants, closest approach included, at which the edges are listed.
inline constexpr int TRACK_SAMPLES = 21;

// ---- Rotation phase --------------------------------------------------------
/// Points on each contour when two contours are compared.
inline constexpr int CONTOUR_POINTS = 60;
inline constexpr int CONTOUR_FIT_ITERATIONS = 40;
inline constexpr double CONTOUR_FIT_TOLERANCE = 1e-9;
/// Rotations at which the change of the silhouette is measured [deg].
inline constexpr std::array<double, 9> PHASE_STEPS_DEG = {
    3.0, 6.0, 10.0, 15.0, 20.0, 30.0, 45.0, 60.0, 90.0};
/// The silhouette is reliable below this fraction of the threshold.
inline constexpr double RELIABLE_PHASE_FRACTION = 0.5;

}  // namespace astdyn::shape
