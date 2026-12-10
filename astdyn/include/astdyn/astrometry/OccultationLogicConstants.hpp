#ifndef ASTDYN_ASTROMETRY_OCCULTATION_LOGIC_CONSTANTS_HPP
#define ASTDYN_ASTROMETRY_OCCULTATION_LOGIC_CONSTANTS_HPP

/**
 * @file OccultationLogicConstants.hpp
 * @brief Numerical constants of the occultation search and of the event
 *        geometry (OccultationLogic and its helpers).
 */

#include <array>
#include <cstddef>

namespace astdyn::astrometry::occultation {

// ---- Units ---------------------------------------------------------------
inline constexpr double HOURS_PER_DAY = 24.0;
inline constexpr double ARCSEC_PER_DEGREE = 3600.0;
inline constexpr double DEGREES_PER_HALF_TURN = 180.0;
/// Gaia frame spin coefficients are in microarcsec/yr: two steps of 1000
/// take them to arcsec/yr.
inline constexpr double MICRO_PER_MILLI = 1000.0;
/// Julian Date of MJD 0.
inline constexpr double MJD_ZERO_JD = 2400000.5;
inline constexpr double J2000_JULIAN_YEAR = 2000.0;

// ---- Search ----------------------------------------------------------------
/// Margin on the shadow distance when the star cone around a segment is
/// built: a star just outside it could still give a valid event.
inline constexpr double SEARCH_RADIUS_MARGIN = 1.5;
/// The SPK system search builds its star cone on the bare shadow distance.
inline constexpr double SYSTEM_SEARCH_RADIUS_MARGIN = 1.0;
/// Closest approach samples in a segment: 2 minutes for a 1-day segment.
inline constexpr int CLOSE_APPROACH_SAMPLES = 720;
/// Below this geocentric distance a segment is not a real body.
inline constexpr double MIN_GEOCENTRIC_DISTANCE_AU = 1e-6;
/// The last segment's t_end can fall a rounding error short of the window
/// end: without the tolerance the loop gets that same segment back forever
/// (seen on a 0.1-day search).
inline constexpr double WINDOW_END_TOLERANCE_DAYS = 1e-8;
/// Diameter filters below this value are disabled.
inline constexpr double MIN_DIAMETER_FILTER_KM = 0.1;
/// Diameter stored for the bodies of an SPK system search.
inline constexpr double SYSTEM_BODY_PLACEHOLDER_DIAMETER_KM = 100.0;
/// Tolerance on the configured maximum Moon phase.
inline constexpr double MOON_PHASE_TOLERANCE = 0.001;
/// Mean Earth radius of the observer proximity filter.
inline constexpr double PROXIMITY_EARTH_RADIUS_KM = 6371.0;

// ---- Star place
// --------------------------------------------------------------
/// Epoch 2016.0 of the Gaia frame rotation, as MJD.
inline constexpr double GAIA_FRAME_EPOCH_MJD = 57388.0;
/// Distance at which the star is put to compute the light deflection: only
/// the direction matters, and it must be far beyond the Sun.
inline constexpr double STAR_DEFLECTION_DISTANCE_M = 1.0e15;

/// Spin of the Gaia DR3 bright-star frame in one magnitude interval,
/// microarcsec/yr: applies to stars fainter than the previous row and
/// brighter than upper_mag.
struct GaiaFrameSpin {
    double upper_mag;
    double omega_x;
    double omega_y;
    double omega_z;
};

/// Stars at least this faint need no frame correction.
inline constexpr double GAIA_FRAME_FAINT_LIMIT_MAG = 13.0;
inline constexpr std::size_t GAIA_FRAME_SPIN_ROWS = 12;
inline constexpr std::array<GaiaFrameSpin, GAIA_FRAME_SPIN_ROWS>
    GAIA_FRAME_SPINS = {{
        {9.00, 18.4, 33.8, -11.3},
        {9.50, 14.0, 30.7, -19.4},
        {10.00, 12.8, 31.4, -11.8},
        {10.50, 13.6, 35.7, -10.5},
        {11.00, 16.2, 50.0, 2.1},
        {11.50, 19.4, 59.9, 0.2},
        {11.75, 21.8, 64.2, 1.0},
        {12.00, 17.7, 65.6, -1.9},
        {12.25, 21.3, 74.8, 2.1},
        {12.50, 25.7, 73.6, 1.0},
        {12.75, 27.3, 76.6, 0.5},
        {GAIA_FRAME_FAINT_LIMIT_MAG, 34.9, 68.9, -2.9},
    }};

// ---- Shadow motion
// -------------------------------------------------------------
/// Seven samples over +/-2 hours: four coefficients to determine, three
/// points of margin to damp the noise of the Chebyshev polynomials.
inline constexpr int MOTION_SAMPLES = 7;
inline constexpr double MOTION_HALF_WINDOW_H = 2.0;
inline constexpr double MIN_MOTION_HALF_WINDOW_H = 0.25;
/// Share of the distance to the segment edge used when the window shrinks.
inline constexpr double MOTION_EDGE_FRACTION = 0.9;
inline constexpr int CUBIC_COEFFICIENTS = 4;
inline constexpr int QUADRATIC_TERM = 2;
inline constexpr int CUBIC_TERM = 3;
/// 3!: the cubic coefficient is the third derivative over 3!.
inline constexpr double CUBIC_TERM_FACTORIAL = 6.0;

// ---- Track
// ---------------------------------------------------------------------
inline constexpr double EARTH_EQUATORIAL_RADIUS_M = 6378137.0;
inline constexpr int TRACK_SAMPLES = 200;
/// Star altitude reported for a track point off the Earth.
inline constexpr double OFF_EARTH_STAR_ALTITUDE_DEG = -90.0;

// ---- HG magnitude
// ----------------------------------------------------------------
/// Occult4 reports -5.00 when the magnitude is unavailable.
inline constexpr double UNKNOWN_MAGNITUDE = -5.0;
inline constexpr double HG_A1 = 3.33;
inline constexpr double HG_B1 = 0.63;
inline constexpr double HG_A2 = 1.87;
inline constexpr double HG_B2 = 1.22;
inline constexpr double DISTANCE_MODULUS_FACTOR = 5.0;
inline constexpr double POGSON_RATIO = 2.5;

// ---- Uncertainty
// -----------------------------------------------------------------
/// Default AAS step metric of the state transition tensor
/// (ASTDYN_STT_PRECISION overrides it).
inline constexpr double DEFAULT_STT_PRECISION = 1e-4;
inline constexpr int LIGHT_TIME_ITERATIONS = 4;

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_ASTROMETRY_OCCULTATION_LOGIC_CONSTANTS_HPP
