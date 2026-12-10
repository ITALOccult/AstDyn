#pragma once
/// Numerical settings of the asteroid perturbation model.

namespace astdyn::ephemeris::asteroid_perturbations {

/// Newton iterations on Kepler's equation and their stopping step [rad].
inline constexpr int KEPLER_MAX_ITERATIONS = 10;
inline constexpr double KEPLER_TOLERANCE_RAD = 1e-12;

/// Closer than this a perturber is skipped: self-gravity or a very close
/// approach would make the point-mass force singular [AU].
inline constexpr double MIN_PERTURBER_DISTANCE_AU = 1e-4;

/// Two epochs this close share the cached perturber positions [days].
inline constexpr double SAME_EPOCH_TOLERANCE_DAYS = 1e-14;

}  // namespace astdyn::ephemeris::asteroid_perturbations
