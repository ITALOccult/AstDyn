/**
 * @file IntegratorDefaults.hpp
 * @brief Default settings of the numerical integrators (constants only).
 */
#ifndef ASTDYN_PROPAGATION_INTEGRATOR_DEFAULTS_HPP
#define ASTDYN_PROPAGATION_INTEGRATOR_DEFAULTS_HPP

namespace astdyn::propagation {

/// Largest step of the adaptive integrators [days].
inline constexpr double DEFAULT_MAX_STEP_DAYS = 100.0;
/// Smallest step of the implicit and Nystrom integrators [days].
inline constexpr double DEFAULT_MIN_STEP_DAYS = 1e-8;

/// RKF78: relative tolerance.
inline constexpr double RKF78_DEFAULT_TOLERANCE = 1e-12;
/// RKF78: smallest step [days] (about 0.1 s).
inline constexpr double RKF78_DEFAULT_MIN_STEP_DAYS = 1e-6;
/// RKF78: stages of the Fehlberg 7(8) tableau.
inline constexpr int RKF78_STAGES = 13;

/// Gauss-Legendre: relative tolerance.
inline constexpr double GAUSS_DEFAULT_TOLERANCE = 1e-12;
/// Gauss-Legendre and Radau IIA: implicit stages.
inline constexpr int IMPLICIT_RK_STAGES = 3;

/// Radau IIA: relative tolerance.
inline constexpr double RADAU_DEFAULT_TOLERANCE = 1e-13;
/// Radau IIA: maximum Newton iterations per step.
inline constexpr int RADAU_DEFAULT_NEWTON_ITERATIONS = 7;

/// GRKN: mixed absolute and relative tolerance.
inline constexpr double GRKN_DEFAULT_TOLERANCE = 1e-12;

/// SABA4: first step and step limits [days], local error tolerance. The
/// tolerance bounds the SABA4 - SABA2 difference of one step, which is
/// the error of SABA2: up to 4.2.1 it was 1e-6 and (203) Pompeja, full
/// model, ended 219 km off after one year and 11500 km after ten. With
/// 1e-10 it is 0.010 and 0.815 km from RKF78 at 1e-14, within 0.01 km of
/// the other integrators at their defaults (measured 2026-12-17).
inline constexpr double SABA4_DEFAULT_INITIAL_STEP_DAYS = 1.0;
inline constexpr double SABA4_DEFAULT_TOLERANCE = 1e-10;
inline constexpr double SABA4_DEFAULT_MIN_STEP_DAYS = 1e-6;

/// AAS: precision parameter.
inline constexpr double AAS_DEFAULT_PRECISION = 1e-2;
/// AAS: order of the scheme.
inline constexpr int AAS_DEFAULT_ORDER = 6;

/// GM of the Sun [AU^3/day^2], central body of GRKN and AAS.
inline constexpr double SUN_GM_AU3_DAY2 = 0.0002959122082855911;
/// Equatorial radius of the Sun [AU], used with J2.
inline constexpr double SUN_EQUATORIAL_RADIUS_AU = 0.004650467261;
/// Radius used by GRKNIntegrator::set_central_body when none is given [AU].
inline constexpr double GRKN_CENTRAL_BODY_RADIUS_AU = 4.6505e-3;

/// OrbFit Dormand-Prince: first step [days].
inline constexpr double ORBFIT_INITIAL_STEP_DAYS = 0.1;
/// OrbFit Dormand-Prince: tolerance.
inline constexpr double ORBFIT_TOLERANCE = 1e-10;
/// OrbFit Dormand-Prince: smallest step [days].
inline constexpr double ORBFIT_MIN_STEP_DAYS = 1e-6;
/// OrbFit Dormand-Prince: largest step [days].
inline constexpr double ORBFIT_MAX_STEP_DAYS = 5.0;
/// OrbFit integrators: step limit, accepted shortfall at the end [day],
/// targets closer than this to the current time are not integrated [day]
inline constexpr int ORBFIT_MAX_STEPS = 1000000;
inline constexpr double ORBFIT_END_TOLERANCE_DAYS = 1e-12;
inline constexpr double ORBFIT_SAME_TIME_DAYS = 1e-10;
/// Derivative evaluations of one RK4 step
inline constexpr int RK4_EVALUATIONS_PER_STEP = 4;

/// |GM - GM_Sun| below which AAS treats the central body as the Sun.
inline constexpr double SUN_GM_MATCH_TOLERANCE = 1e-5;

/// Slots of the per-step cache of planetary positions in Propagator.
inline constexpr int PLANET_CACHE_SLOTS = 10;

}  // namespace astdyn::propagation

#endif  // ASTDYN_PROPAGATION_INTEGRATOR_DEFAULTS_HPP
