#pragma once
#include <cmath>

namespace orbfit {

// Gravitational constant * solar mass (AU^3 / day^2)
constexpr double GM_SUN = 2.959122082855911e-4;

// Planetary GM values (AU^3 / day^2) — DE431 values
constexpr double GM_MERCURY = 4.912547451450812e-11;
constexpr double GM_VENUS = 7.243452486162703e-10;
constexpr double GM_EARTH = 8.887692445125634e-10;
constexpr double GM_MOON = 1.093189450742374e-11;
constexpr double GM_MARS = 9.549535105779258e-11;
constexpr double GM_JUPITER = 2.825345909524226e-7;
constexpr double GM_SATURN = 8.459715185680659e-8;
constexpr double GM_URANUS = 1.292024916781969e-8;
constexpr double GM_NEPTUNE = 1.524358900784276e-8;

// Speed of light (AU/day)
constexpr double CLIGHT = 173.14463267424034;

// Astronomical unit (km)
constexpr double AU_KM = 1.495978707e8;

// Earth radius (AU)
constexpr double EARTH_RADIUS = 4.263523e-5;

// Conversion factors
constexpr double DEG2RAD = M_PI / 180.0;
constexpr double RAD2DEG = 180.0 / M_PI;
constexpr double ARCSEC2RAD = DEG2RAD / 3600.0;
constexpr double RAD2ARCSEC = 3600.0 * RAD2DEG;

// J2000.0 epoch (Julian Date)
constexpr double JD_J2000 = 2451545.0;

// Days per Julian year
constexpr double DAY_PER_YEAR = 365.25;

// solve_linear: pivots below this are treated as singular
constexpr double SINGULAR_PIVOT = 1e-15;

// Kepler's equation (Halley): start from E = pi above this eccentricity
constexpr double KEPLER_HIGH_ECCENTRICITY = 0.8;
constexpr int KEPLER_MAX_ITERATIONS = 50;
constexpr double KEPLER_TOLERANCE = 1e-12;

// state_to_elements: node vector and eccentricity treated as zero below
constexpr double NODE_THRESHOLD = 1e-15;
constexpr double CIRCULAR_THRESHOLD = 1e-10;

// elements_jacobian: finite-difference step, relative to max(|p|, minimum)
constexpr int ELEMENT_COUNT = 6;
constexpr int POSITION_COMPONENTS = 3;
constexpr double JACOBIAN_RELATIVE_STEP = 1e-6;
constexpr double JACOBIAN_MIN_SCALE = 1e-10;

// Planets with a mean-element orbit (Mercury..Neptune and the Moon) and the
// eight that perturb the heliocentric motion
constexpr int PLANET_COUNT = 9;
constexpr int PERTURBING_PLANETS = 8;

// planet_state_cached: empty slot, and epochs taken as equal [day]
constexpr double CACHE_EMPTY_EPOCH = -1e30;
constexpr double CACHE_EPOCH_TOLERANCE = 1e-9;

// predict(): light-time iterations after the first guess
constexpr int LIGHT_TIME_ITERATIONS = 3;

// Mean obliquity of the ecliptic used by predict() [deg]
constexpr double OBLIQUITY_DEG = 23.4392911;

// Gauss initial orbit determination
constexpr double GAUSS_COPLANAR_THRESHOLD = 1e-12;
constexpr double GAUSS_SERIES_DENOMINATOR = 6.0;  // f,g series: tau^2 / 6
constexpr double GAUSS_POLY_R8 = 8.0;  // exponents of r^8 + a r^6 + b r^3
constexpr double GAUSS_POLY_R6 = 6.0;
constexpr double GAUSS_POLY_R3 = 3.0;
constexpr int GAUSS_NEWTON_MAX_ITERATIONS = 100;
constexpr double GAUSS_DERIVATIVE_FLOOR = 1e-15;
constexpr double GAUSS_MIN_RADIUS_AU = 0.1;
constexpr double GAUSS_RADIUS_TOLERANCE_AU = 1e-12;
constexpr double HERRICK_GIBBS_DENOMINATOR = 12.0;
constexpr double LAPLACE_DEGENERATE_THRESHOLD = 1e-14;
constexpr int IOD_OBSERVATION_COUNT = 3;

// Integrated state: position and velocity
constexpr int STATE_COMPONENTS = 6;

// propagate_stm works on the state followed by the 6x6 STM, row-major
constexpr int AUGMENTED_COMPONENTS =
    STATE_COMPONENTS + STATE_COMPONENTS * STATE_COMPONENTS;

// Julian century [day]
constexpr double DAYS_PER_CENTURY = 36525.0;

// 1PN acceleration (PPN beta = gamma = 1): 4 mu / r, 4 (r.v), 3/2
constexpr double PN_COEFFICIENT = 4.0;
constexpr double PN_RADIAL_VELOCITY_FACTOR = 3.0 / 2.0;

// IntegratorOptions defaults: tolerances, steps [day]
constexpr double DEFAULT_RELATIVE_TOLERANCE = 1e-10;
constexpr double DEFAULT_ABSOLUTE_TOLERANCE = 1e-12;
constexpr double DEFAULT_INITIAL_STEP_DAY = 0.1;
constexpr double DEFAULT_MAX_STEP_DAY = 5.0;
constexpr double DEFAULT_MIN_STEP_DAY = 1e-6;

// RK4 weights (k1 + 2 k2 + 2 k3 + k4) / 6
constexpr double RK4_DENOMINATOR = 6.0;

// propagate_stm: finite-difference step of the EOM Jacobian, step limit
constexpr double STM_JACOBIAN_STEP = 1e-7;
constexpr int STM_MAX_STEPS = 100000;

// Differential corrections (Gauss-Newton / Levenberg-Marquardt)
constexpr int DC_MIN_OBSERVATIONS = 3;
constexpr int DC_MAX_ITERATIONS = 50;
constexpr double DC_CONVERGENCE_RMS_ARCSEC = 1e-5;
constexpr double DC_CONVERGENCE_STEP = 1e-10;
constexpr double DC_LAMBDA_INITIAL = 1e-3;
constexpr double DC_LAMBDA_REJECT_FACTOR = 10.0;   // singular or implausible
constexpr double DC_LAMBDA_ADAPT_FACTOR = 3.0;     // accepted / worse step
constexpr double DC_LAMBDA_MIN = 1e-10;
constexpr double DC_LAMBDA_MAX = 1e6;
constexpr double DC_RMS_START = 1e30;
constexpr double DC_MIN_SEMIMAJOR_AXIS_AU = 0.01;
constexpr double DC_MAX_SEMIMAJOR_AXIS_AU = 1e4;

// FitResult::print layout
constexpr int FIT_LABEL_WIDTH = 8;
constexpr int FIT_DISTANCE_PRECISION = 8;
constexpr int FIT_ANGLE_PRECISION = 6;
constexpr int FIT_EPOCH_PRECISION = 3;
constexpr int FIT_RMS_PRECISION = 4;
constexpr int DC_VERBOSE_PRECISION = 6;

// Jacobi eigen-decomposition of the 6x6 covariance (LOV direction)
constexpr int JACOBI_MAX_SWEEPS = 100;
constexpr double JACOBI_OFF_DIAGONAL_TOLERANCE = 1e-15;
constexpr double JACOBI_SKIP_THRESHOLD = 1e-14;
constexpr int LOV_DEFAULT_SAMPLES = 101;

// moid_estimate: approximate Earth orbit and grid
constexpr double MOID_EARTH_ECCENTRICITY = 0.0167;
constexpr double MOID_EARTH_PERIHELION_ARG_RAD = 1.7966;
constexpr int MOID_DEFAULT_GRID = 360;
constexpr double MOID_START_AU = 1e10;

// find_close_approaches
constexpr int EARTH_PLANET_INDEX = 2;
constexpr double CLOSE_APPROACH_ALERT_AU = 0.05;
constexpr double CLOSE_APPROACH_SCAN_STEP_DAY = 1.0;
constexpr double CLOSE_APPROACH_START_AU = 1e10;
constexpr int CLOSE_APPROACH_REFINEMENTS = 50;
constexpr double CLOSE_APPROACH_TIME_TOLERANCE_DAY = 1e-5;
constexpr double SECONDS_PER_DAY = 86400.0;

// Palermo scale: f_bg = 0.03 E^-0.8 impacts/yr, E = (d / 0.1 km)^3 10 MT
constexpr double PALERMO_REFERENCE_DIAMETER_KM = 0.1;
constexpr double PALERMO_REFERENCE_ENERGY_MT = 10.0;
constexpr double PALERMO_BACKGROUND_RATE = 0.03;
constexpr double PALERMO_ENERGY_EXPONENT = -0.8;
constexpr double PALERMO_UNDEFINED = -1e10;

// Matrix::print column width and significant digits
constexpr int PRINT_WIDTH = 14;
constexpr int PRINT_PRECISION = 6;

// Exponent of the inverse-square law written as |d|^3
constexpr double CUBE_EXPONENT = 3.0;

}  // namespace orbfit
