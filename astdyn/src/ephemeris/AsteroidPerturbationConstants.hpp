#pragma once
#include <cstddef>

/// Numerical settings of the asteroid perturbation model.

namespace astdyn::ephemeris::asteroid_perturbations {

/// Newton iterations on Kepler's equation and their stopping step [rad].
inline constexpr int KEPLER_MAX_ITERATIONS = 10;
inline constexpr double KEPLER_TOLERANCE_RAD = 1e-12;

/// Closer than this a perturber is skipped: self-gravity or a very close
/// approach would make the point-mass force singular [AU].
inline constexpr double MIN_PERTURBER_DISTANCE_AU = 1e-4;

/// Gradient of a point-mass pull: -GM/d^3 I + 3 GM d d^T / d^5.
inline constexpr double POINT_MASS_GRADIENT_FACTOR = 3.0;

/// Epochs whose positions are kept: 9 MB with 373 bodies.
inline constexpr std::size_t MAX_STORED_EPOCHS = 1024;

}  // namespace astdyn::ephemeris::asteroid_perturbations
