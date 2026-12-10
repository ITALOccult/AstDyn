/**
 * @file Constants.hpp
 * @brief Physical and astronomical constants for orbital mechanics
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 *
 * Constants converted from Fortran fund_const module.
 * Values from IAU 2015 and JPL DE431 ephemeris.
 */

#ifndef ASTDYN_CORE_CONSTANTS_HPP
#define ASTDYN_CORE_CONSTANTS_HPP

#include <cmath>

namespace astdyn {
namespace constants {

// ============================================================================
// Mathematical Constants
// ============================================================================

/// Pi
constexpr double PI = 3.14159265358979323846;

/// Pi/2
constexpr double HALF_PI = PI / 2.0;

/// 2*Pi
constexpr double TWO_PI = 2.0 * PI;

/// Tau (2*Pi)
constexpr double TAU = TWO_PI;

/// Degrees to radians conversion factor
constexpr double DEG_TO_RAD = PI / 180.0;

/// Radians to degrees conversion factor
constexpr double RAD_TO_DEG = 180.0 / PI;

/// Arcseconds to radians
constexpr double ARCSEC_TO_RAD = PI / (180.0 * 3600.0);

/// Degrees in half a turn (pi radians)
constexpr double HALF_TURN_DEG = 180.0;

/// Degrees in a full circle
constexpr double FULL_CIRCLE_DEG = 360.0;

/// Degrees in a right angle (|declination| and |latitude| limit)
constexpr double RIGHT_ANGLE_DEG = 90.0;

/// Radians to arcseconds
constexpr double RAD_TO_ARCSEC = (180.0 * 3600.0) / PI;

/// Milliarcseconds in an arcsecond
constexpr double MAS_PER_ARCSEC = 1000.0;

// ============================================================================
// Time Constants
// ============================================================================

/// Julian Date of J2000.0 epoch
constexpr double JD2000 = 2451545.0;

/// Julian Date of J2016.0 epoch (Gaia DR3 reference epoch)
constexpr double JD2016 = 2457389.0;

/// Modified Julian Date of J2000.0 epoch
constexpr double MJD2000 = 51544.5;

/// Seconds per day
constexpr double SECONDS_PER_DAY = 86400.0;

/// Julian days start at noon: JD - 0.5 is the preceding midnight
constexpr double JD_MIDNIGHT_OFFSET = 0.5;

/// Meters in a kilometer
constexpr double METERS_PER_KM = 1000.0;

/// Cubic meters in a cubic kilometer
constexpr double M3_PER_KM3 = 1e9;

/// Seconds per hour
constexpr double SECONDS_PER_HOUR = 3600.0;

/// Seconds in a minute
constexpr double SECONDS_PER_MINUTE = 60.0;

/// Mean rotation of the Earth relative to the Sun [deg/h]. Over the minutes a
/// shadow takes to cross the Earth the sidereal excess (0.04 deg/h) is noise.
constexpr double EARTH_ROTATION_DEG_PER_HOUR = 15.0;

/// Alias for SECONDS_PER_DAY
constexpr double DAY = SECONDS_PER_DAY;

/// Days per Julian year
constexpr double DAYS_PER_YEAR = 365.25;

/// Seconds per Julian year
constexpr double YEAR = DAYS_PER_YEAR * SECONDS_PER_DAY;

/// Gaia DR3 reference epoch JD
constexpr double GAIA_EPOCH_JD = JD2016;

/// Days per Julian century
constexpr double DAYS_PER_CENTURY = 36525.0;

/// TAI-TT offset in seconds (32.184s)
constexpr double TT_MINUS_TAI_SECONDS = 32.184;

/// Placeholder for leap seconds (UTC-TAI difference)
constexpr double CURRENT_UTC_TAI_DIFF_SECONDS = 37.0;

// ============================================================================
// Fundamental Astronomical Constants (IAU 2015)
// ============================================================================

/// Speed of light in vacuum [km/s]
constexpr double C_LIGHT = 299792.458;

/// Astronomical Unit [km] (IAU 2012/2015)
constexpr double AU = 149597870.700;

/// Parsec to Meters [m]
constexpr double PARSEC_TO_M = 3.085677581e16;

/// Gaussian gravitational constant [AU^(3/2) / (M_sun^(1/2) * day)]
constexpr double K_GAUSS = 0.01720209895;

/// Solar radius [km] (IAU 2015)
constexpr double R_SUN = 695700.0;

/// Solar radius [AU]
constexpr double R_SUN_AU = R_SUN / AU;

/// Earth equatorial radius [km] (WGS84)
constexpr double R_EARTH_EQUATORIAL = 6378.137;

/// Earth equatorial radius [m] (WGS84 semi-major axis)
constexpr double WGS84_SEMI_MAJOR_AXIS_M = 6378137.0;

/// Earth flattening (WGS84)
constexpr double EARTH_FLATTENING = 1.0 / 298.257223563;

/// Earth J2 harmonic coefficient (WGS84)
constexpr double EARTH_J2 = 0.001082626322;

/// Sun J2 harmonic coefficient
constexpr double SUN_J2 = 2.2e-7;

/// Obliquity of the Ecliptic at J2000.0 [rad] (IAU 2006: 84381.406 arcsec).
/// This is the fixed value at J2000.0.  For a time-varying value use
/// coordinates::ReferenceFrame::mean_obliquity(epoch).
constexpr double OBLIQUITY_J2000 = 84381.406 * ARCSEC_TO_RAD;

/// Obliquita' che DEFINISCE il frame ECLIPJ2000 (IAU 1976), in radianti.
///
/// Distinta da OBLIQUITY_J2000, che e' la migliore stima moderna (IAU 2006).
/// La differenza e' di 42 mas e non riguarda l'accuratezza: gli elementi
/// orbitali di AstDyS, NEODyS e JPL sono riferiti a un piano eclittico
/// costruito con QUESTO angolo, e ruotarli con l'altro introduce una rotazione
/// spuria — 55 km sulla traccia d'ombra di (316) Goberta a 2.73 AU, misurati
/// contro due corde osservate.
///
/// Occult4 mantiene la stessa distinzione: due costanti separate, e questa nel
/// modulo delle occultazioni.
constexpr double OBLIQUITY_ECLIPJ2000 = 84381.448 * ARCSEC_TO_RAD;

// ============================================================================
// Sky Geometry Constants
// ============================================================================

/// standard Sun altitude limit for daylight [deg] (refraction + disk radius ~
/// 50')
constexpr double SUN_ALTITUDE_LIMIT_DEG = -0.833;

/// twilight limits [deg]
constexpr double TWILIGHT_CIVIL_DEG = -6.0;
constexpr double TWILIGHT_NAUTICAL_DEG = -12.0;
constexpr double TWILIGHT_ASTRONOMICAL_DEG = -18.0;

// ============================================================================
// Gravitational Parameters [km^3/s^2], JPL DE440
// Source: NAIF gm_de440.tpc
// (https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/gm_de440.tpc,
// downloaded 2026-12-06). For Mercury..Pluto the SYSTEM values (NAIF 1-9),
// because the SPK gives the positions of the system barycentres.
// This is the only GM table: ephemeris::PlanetaryData refers to it.
// ============================================================================

/// GM Sun: the Gaussian k^2 in km^3/s^2 (k^2 AU^3/day^2 with AU = 149597870.7
/// km), NOT DE440's 132712440041.27942 (BODY10). The dynamics uses k^2
/// (constants::GMS), and AstDyS/OrbFit elements are Gaussian: element <->
/// Cartesian conversions must use the same value. DE440's is 5e-12 smaller,
/// 0.02 km in 1000 days on a two-body orbit (measured 2026-12-06).
constexpr double GM_SUN = 132712440041.939400;

/// GM Mercury (BODY1)
constexpr double GM_MERCURY = 22031.868551400003;

/// GM Venus (BODY2)
constexpr double GM_VENUS = 324858.592;

/// GM Earth+Moon system (BODY3)
constexpr double GM_EARTH_MOON = 403503.23562548019;

/// GM Earth alone (BODY399)
constexpr double GM_EARTH = 398600.43550702266;

/// GM Moon (BODY301)
constexpr double GM_MOON = 4902.8001184575496;

/// GM Mars system (BODY4)
constexpr double GM_MARS = 42828.375815756102;

/// GM Jupiter system (BODY5)
constexpr double GM_JUPITER = 126712764.09999998;

/// GM Saturn system (BODY6)
constexpr double GM_SATURN = 37940584.841799997;

/// GM Uranus system (BODY7)
constexpr double GM_URANUS = 5794556.3999999985;

/// GM Neptune system (BODY8)
constexpr double GM_NEPTUNE = 6836527.1005803989;

/// GM Pluto system (BODY9)
constexpr double GM_PLUTO = 975.5;

// ============================================================================
// Planetary Radii [km] (IAU 2015 reference values)
// ============================================================================

constexpr double R_MERCURY = 2439.7;   // Mercury
constexpr double R_VENUS = 6051.8;     // Venus
constexpr double R_EARTH = 6371.0084;  // Earth (nominal mean volumetric)
constexpr double R_MARS = 3389.5;      // Mars
constexpr double R_JUPITER = 69911.0;  // Jupiter
constexpr double R_SATURN = 58232.0;   // Saturn
constexpr double R_URANUS = 25362.0;   // Uranus
constexpr double R_NEPTUNE = 24622.0;  // Neptune
constexpr double R_PLUTO = 1188.3;     // Pluto
constexpr double R_MOON = 1737.4;      // Moon

// ============================================================================
// Gravitational Parameters in AU³/day² (for orbit propagation)
// ============================================================================

/// Conversion factor: km³/s² to AU³/day²
constexpr double GM_KM3S2_TO_AU3DAY2 =
    (SECONDS_PER_DAY * SECONDS_PER_DAY) / (AU * AU * AU);

/// GM Mercury [AU³/day²]
constexpr double GM_MERCURY_AU = GM_MERCURY * GM_KM3S2_TO_AU3DAY2;

/// GM Venus [AU³/day²]
constexpr double GM_VENUS_AU = GM_VENUS * GM_KM3S2_TO_AU3DAY2;

/// GM Earth alone [AU³/day²]
constexpr double GM_EARTH_AU = GM_EARTH * GM_KM3S2_TO_AU3DAY2;

/// GM Earth+Moon system [AU³/day²]
constexpr double GM_EARTH_MOON_AU = GM_EARTH_MOON * GM_KM3S2_TO_AU3DAY2;

/// GM Mars system [AU³/day²]
constexpr double GM_MARS_AU = GM_MARS * GM_KM3S2_TO_AU3DAY2;

/// GM Jupiter system [AU³/day²]
constexpr double GM_JUPITER_AU = GM_JUPITER * GM_KM3S2_TO_AU3DAY2;

/// GM Saturn system [AU³/day²]
constexpr double GM_SATURN_AU = GM_SATURN * GM_KM3S2_TO_AU3DAY2;

/// GM Uranus system [AU³/day²]
constexpr double GM_URANUS_AU = GM_URANUS * GM_KM3S2_TO_AU3DAY2;

/// GM Neptune system [AU³/day²]
constexpr double GM_NEPTUNE_AU = GM_NEPTUNE * GM_KM3S2_TO_AU3DAY2;

/// GM Moon [AU³/day²]
constexpr double GM_MOON_AU = GM_MOON * GM_KM3S2_TO_AU3DAY2;

// ============================================================================
// Heliocentric Gravitational Constant
// ============================================================================

/// GMS = k^2 [AU^3/day^2]
constexpr double GMS = K_GAUSS * K_GAUSS;

/// GMS in SI units [km^3/s^2]
constexpr double GMS_SI = GM_SUN;

// ============================================================================
// Gravitational Parameters in AU³/day² (for orbit propagation)
// ============================================================================

/// Speed of light in AU/day
constexpr double SPEED_OF_LIGHT_AU_PER_DAY = C_LIGHT * SECONDS_PER_DAY / AU;

/// Total solar irradiance at 1 AU [W/m^2], IAU 2015 Resolution B3 nominal
/// value.
constexpr double SOLAR_IRRADIANCE_1AU_W_M2 = 1361.0;
/// Solar radiation pressure on a totally absorbing surface at 1 AU [N/m^2 =
/// Pa].
constexpr double SOLAR_PRESSURE_1AU_PA =
    SOLAR_IRRADIANCE_1AU_W_M2 / (C_LIGHT * 1000.0);

// ============================================================================
// Mass Ratios (Planet/Sun)
// ============================================================================

/// Reciprocal of Sun/Mercury mass ratio
constexpr double MERCURY_MASS_RATIO = 1.0 / 6023600.0;

/// Reciprocal of Sun/Venus mass ratio
constexpr double VENUS_MASS_RATIO = 1.0 / 408523.71;

/// Reciprocal of Sun/Earth+Moon mass ratio
constexpr double EARTH_MOON_MASS_RATIO = 1.0 / 328900.56;

/// Reciprocal of Sun/Mars mass ratio
constexpr double MARS_MASS_RATIO = 1.0 / 3098708.0;

/// Reciprocal of Sun/Jupiter mass ratio
constexpr double JUPITER_MASS_RATIO = 1.0 / 1047.3486;

/// Reciprocal of Sun/Saturn mass ratio
constexpr double SATURN_MASS_RATIO = 1.0 / 3497.898;

/// Reciprocal of Sun/Uranus mass ratio
constexpr double URANUS_MASS_RATIO = 1.0 / 22902.98;

/// Reciprocal of Sun/Neptune mass ratio
constexpr double NEPTUNE_MASS_RATIO = 1.0 / 19412.24;

/// Reciprocal of Sun/Pluto mass ratio
constexpr double PLUTO_MASS_RATIO = 1.0 / 1.35e8;

// ============================================================================
// Planetary Data (Mean Orbital Elements - Approximate)
// ============================================================================

namespace planets {
/// Planet ID codes (compatible with JPL HORIZONS)
enum class PlanetID {
    MERCURY = 1,
    VENUS = 2,
    EARTH = 3,
    MARS = 4,
    JUPITER = 5,
    SATURN = 6,
    URANUS = 7,
    NEPTUNE = 8,
    PLUTO = 9,
    MOON = 10,
    SUN = 0
};
}  // namespace planets

// ============================================================================
// Relativistic Constants
// ============================================================================

/// Schwarzschild radius of the Sun [km]
constexpr double SCHWARZSCHILD_SUN = 2.0 * GMS_SI / (C_LIGHT * C_LIGHT);

/// 1/c^2 in AU and day units [day^2/AU^2]
constexpr double INV_C2_AU =
    SECONDS_PER_DAY * SECONDS_PER_DAY / (C_LIGHT * C_LIGHT * AU * AU);

// ============================================================================
// Conversion Factors
// ============================================================================

/// AU to km
constexpr double AU_TO_KM = AU;

/// km to AU
constexpr double KM_TO_AU = 1.0 / AU;

/// AU/day to km/s
constexpr double AU_PER_DAY_TO_KM_PER_S = AU / SECONDS_PER_DAY;

/// km/s to AU/day
constexpr double KM_PER_S_TO_AU_PER_DAY = SECONDS_PER_DAY / AU;

/// Solar mass in kg
constexpr double SOLAR_MASS_KG = 1.98847e30;

// ============================================================================
// Numerical Tolerances
// ============================================================================

/// Machine epsilon for double precision
constexpr double EPSILON = 1.0e-15;

/// Small value for comparisons
constexpr double SMALL = 1.0e-12;

/// Large value
constexpr double LARGE = 1.0e30;

/// Default convergence tolerance
constexpr double DEFAULT_TOLERANCE = 1.0e-14;

}  // namespace constants
}  // namespace astdyn

#endif  // ASTDYN_CORE_CONSTANTS_HPP
