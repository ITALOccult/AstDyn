/**
 * @file TimeConstants.hpp
 * @brief Offsets between time scales and Julian date origins.
 */
#ifndef ASTDYN_TIME_TIME_CONSTANTS_HPP
#define ASTDYN_TIME_TIME_CONSTANTS_HPP

namespace astdyn::time {

/// TAI - UTC offset for leap seconds (changes periodically), as of 2025.
constexpr int LEAP_SECONDS_2025 = 37;

/// TT - TAI constant offset (32.184 seconds)
constexpr double TT_MINUS_TAI = 32.184;

/// GPS - TAI constant offset (-19 seconds)
constexpr double GPS_MINUS_TAI = -19.0;

/// Julian Date of MJD 0 (1858-11-17T00:00).
constexpr double MJD_ZERO_JD = 2400000.5;

}  // namespace astdyn::time

#endif  // ASTDYN_TIME_TIME_CONSTANTS_HPP
