/**
 * @file StateTransitionTensorConstants.hpp
 * @brief Step control of StateTransitionTensor (as AASIntegrator's).
 */
#ifndef ASTDYN_PROPAGATION_STATE_TRANSITION_TENSOR_CONSTANTS_HPP
#define ASTDYN_PROPAGATION_STATE_TRANSITION_TENSOR_CONSTANTS_HPP

namespace astdyn::propagation::stt {

/// Default precision of the force-gradient step metric.
inline constexpr double DEFAULT_PRECISION = 1e-4;

/// Yoshida-4: w1 = 1 / (2 - 2^(1/3)).
inline constexpr double CUBE_ROOT_EXPONENT = 1.0 / 3.0;

/// Step = precision * this / sqrt(spectral radius of the force gradient).
inline constexpr double STEP_PRECISION_SCALE = 50.0;

/// Floor on the spectral radius, against a division by zero.
inline constexpr double MIN_SPECTRAL_RADIUS = 1e-20;

/// At least this many steps per shortest orbital period.
inline constexpr double STEPS_PER_MIN_PERIOD = 20.0;

/// Step limits [days].
inline constexpr double MIN_STEP_DAYS = 1e-8;
inline constexpr double MAX_STEP_DAYS = 100.0;

/// The span counts as covered within this [days].
inline constexpr double END_TOLERANCE_DAYS = 1e-12;

/// Starting value of the smallest step, for the ASTDYN_STT_STEPS report.
inline constexpr double STEP_REPORT_START_DAYS = 1e300;

}  // namespace astdyn::propagation::stt

#endif  // ASTDYN_PROPAGATION_STATE_TRANSITION_TENSOR_CONSTANTS_HPP
