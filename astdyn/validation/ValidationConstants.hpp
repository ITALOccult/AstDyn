/**
 * @file ValidationConstants.hpp
 * @brief Settings and command-line layout of astdyn_validation.
 */
#ifndef ASTDYN_VALIDATION_CONSTANTS_HPP
#define ASTDYN_VALIDATION_CONSTANTS_HPP

namespace validation_settings {

/// RKF78 settings of the IOccultCalc application default.
inline constexpr double INITIAL_STEP_DAYS = 0.1;
inline constexpr double INTEGRATION_TOLERANCE = 1e-14;

/// Observing-condition filters switched off: any altitude is accepted.
inline constexpr double ANY_ALTITUDE_DEG = -90.0;

/// astdyn_validation COMMAND NUMBER ORBIT VALUES...
inline constexpr int COMMAND_ARGUMENT = 1;
inline constexpr int NUMBER_ARGUMENT = 2;
inline constexpr int ORBIT_ARGUMENT = 3;
inline constexpr int FIRST_VALUE_ARGUMENT = 4;
inline constexpr int MIN_ARGUMENTS = FIRST_VALUE_ARGUMENT + 1;

/// event: CATALOG GAIA_ID START_MJD END_MJD COVARIANCE_EQ1.
inline constexpr int EVENT_VALUES = 5;
inline constexpr int EVENT_ARGUMENTS = FIRST_VALUE_ARGUMENT + EVENT_VALUES;
inline constexpr int EVENT_START_VALUE = 2;
inline constexpr int EVENT_END_VALUE = 3;
inline constexpr int EVENT_COVARIANCE_VALUE = 4;

}  // namespace validation_settings

#endif  // ASTDYN_VALIDATION_CONSTANTS_HPP
