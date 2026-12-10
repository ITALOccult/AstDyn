#pragma once
/// Conventions of the occelmnt (Occult4) event format and their units.

namespace astdyn::pipeline::occelmnt {

/// Equatorial Earth radius the fundamental-plane coordinates are scaled by.
inline constexpr double EARTH_RADIUS_M = 6378137.0;
inline constexpr double SECONDS_PER_HOUR = 3600.0;
inline constexpr double HOURS_PER_DAY = 24.0;
inline constexpr double DEG_PER_HOUR_OF_RA = 15.0;
inline constexpr double SECONDS_PER_DAY = 86400.0;
inline constexpr double MJD_OF_UNIX_EPOCH = 40587.0;

/// Taylor coefficients of the shadow-axis polynomial: 1/2! and 3!.
inline constexpr double HALF = 0.5;
inline constexpr double THIRD_ORDER_FACTORIAL = 6.0;

/// Magnitudes: range accepted as real, and the format's placeholders.
inline constexpr double BRIGHTEST_USABLE_MAG = -2.0;
inline constexpr double FAINTEST_USABLE_MAG = 30.0;
inline constexpr double MAG_ABSENT = 99.0;
inline constexpr double OBJECT_MAG_UNKNOWN = -5.0;
/// Occult4's asteroid colour without data: R = V - 0.45.
inline constexpr double ASTEROID_V_MINUS_R = 0.45;
/// Occult4's R from V and B: R = 1.54 V - 0.54 B.
inline constexpr double R_FROM_V = 1.54;
inline constexpr double R_FROM_B = 0.54;
/// Pogson: m = -2.5 log10(F), F = 10^(-0.4 m).
inline constexpr double POGSON_RATIO = 2.5;
inline constexpr double POGSON_EXPONENT = 0.4;
inline constexpr double TEN = 10.0;
/// Standard log(r) coefficient of the asteroid magnitude law.
inline constexpr double COEFF_LOG_R = 5.0;

/// "Not set" / "check not done" in the format.
inline constexpr double NOT_SET = -1.0;
inline constexpr int NOT_CHECKED = -1;

/// Event id: yyyymmdd_ plus the last characters of the star designation.
inline constexpr int STAR_ID_TAIL_LENGTH = 6;
inline constexpr int TEXT_BUFFER_SIZE = 32;

/// Positional designation: sexagesimal parts and the rounding limits of the
/// printed seconds (RA two decimals, Dec one decimal, truncated).
inline constexpr double SIXTY = 60.0;
inline constexpr int MINUTES_PER_HOUR = 60;
inline constexpr int HOURS_PER_TURN = 24;
inline constexpr double RA_SECONDS_ROUND_UP = 59.995;
inline constexpr double DEC_SECONDS_ROUND_UP = 59.95;
inline constexpr double DEC_SECONDS_DECIMALS = 10.0;

}  // namespace astdyn::pipeline::occelmnt
