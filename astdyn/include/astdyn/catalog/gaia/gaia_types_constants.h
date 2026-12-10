/**
 * @file gaia_types_constants.h
 * @brief Epochs, ranges, defaults and calendar coefficients of the Gaia
 *        catalog types (constants only).
 */
#ifndef IOC_GAIA_TYPES_CONSTANTS_H
#define IOC_GAIA_TYPES_CONSTANTS_H

namespace ioc::gaia::type_constants {

/// Epochs (Julian Date) and the Julian year.
inline constexpr double JD_J2000 = 2451545.0;
inline constexpr double JD_J2016 = 2457389.0;  ///< Gaia DR3 epoch
inline constexpr double JD_MINUS_MJD = 2400000.5;
inline constexpr double DAYS_PER_JULIAN_YEAR = 365.25;
inline constexpr double YEAR_OF_J2000 = 2000.0;
inline constexpr double HOURS_PER_DAY = 24.0;
inline constexpr double HALF_DAY = 0.5;

/// Sky ranges (degrees) and plausible G magnitudes.
inline constexpr double HALF_TURN_DEG = 180.0;
inline constexpr double FULL_TURN_DEG = 360.0;
inline constexpr double POLE_DEC_DEG = 90.0;
inline constexpr double BRIGHTEST_G_MAG = -5.0;
inline constexpr double FAINTEST_G_MAG = 30.0;
inline constexpr double MAS_PER_DEGREE = 3600000.0;

/// Proper motion is not applied for shorter intervals or at the poles.
inline constexpr double MIN_PROPAGATION_YEARS = 1e-9;
inline constexpr double MIN_COS_DEC = 1e-6;

/// Query defaults.
inline constexpr double DEFAULT_MAX_G_MAG = 20.0;
inline constexpr double DEFAULT_CORRIDOR_HALF_WIDTH_DEG = 0.5;
inline constexpr double DEFAULT_ORBIT_WIDTH_DEG = 0.1;
inline constexpr double PERCENT = 100.0;
inline constexpr int JSON_DECIMALS = 6;

/// Calendar date -> JD (Meeus, integer arithmetic).
inline constexpr int MEEUS_MONTH_SHIFT = 14;
inline constexpr int MONTHS_PER_YEAR = 12;
inline constexpr int MEEUS_YEAR_OFFSET = 4800;
inline constexpr int MEEUS_MARCH_OFFSET = 3;
inline constexpr int MEEUS_MONTH_DAYS = 153;
inline constexpr int MEEUS_MONTH_DIVISOR = 5;
inline constexpr int DAYS_PER_YEAR = 365;
inline constexpr int LEAP_YEAR_EVERY = 4;
inline constexpr int CENTURY = 100;
inline constexpr int GREGORIAN_CYCLE = 400;
inline constexpr int MEEUS_DAY_OFFSET = 32045;

/// JD -> calendar date.
inline constexpr int CALENDAR_B_OFFSET = 1537;
inline constexpr double CALENDAR_C_OFFSET = 122.1;
inline constexpr double MEAN_MONTH_DAYS = 30.6001;
inline constexpr int FIRST_MONTH_OF_NEXT_YEAR = 14;
inline constexpr int MONTH_SHIFT_LATE = 13;
inline constexpr int JANUARY_FEBRUARY_END = 2;
inline constexpr int YEAR_OFFSET_EARLY = 4716;
inline constexpr int YEAR_OFFSET_LATE = 4715;

}  // namespace ioc::gaia::type_constants

#endif  // IOC_GAIA_TYPES_CONSTANTS_H
