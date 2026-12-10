/**
 * @file MPCFormat.hpp
 * @brief Columns and constants of the MPC 80-column observation format.
 */
#ifndef ASTDYN_IO_MPC_FORMAT_HPP
#define ASTDYN_IO_MPC_FORMAT_HPP

#include <cstddef>

namespace astdyn::io::mpc80 {

/// A fixed-width field: first column (0-based) and width.
struct Column {
    std::size_t start;
    std::size_t width;
};

inline constexpr std::size_t LINE_LENGTH = 80;
inline constexpr Column DESIGNATION{0, 12};
inline constexpr Column DATE{15, 17};
inline constexpr Column RIGHT_ASCENSION{32, 12};
inline constexpr Column DECLINATION{44, 12};
inline constexpr Column MAGNITUDE{65, 6};
inline constexpr Column OBSERVATORY{77, 3};

/// Column 15 (note 2) holds 's' on the second line of a satellite
/// observation: the observer's position in km, not RA/Dec.
inline constexpr std::size_t NOTE2_COLUMN = 14;
inline constexpr char SATELLITE_OFFSET_NOTE = 's';

/// Packed date "KYY MM DD.ddddd": century letter, year, month, day.
struct PackedCentury {
    char letter;
    int first_year;
};
inline constexpr PackedCentury PACKED_CENTURIES[] = {
    {'I', 1800}, {'J', 1900}, {'K', 2000}};
inline constexpr Column PACKED_YEAR{1, 2};
inline constexpr Column PACKED_MONTH{4, 2};
inline constexpr std::size_t PACKED_DAY_START = 7;

/// Sexagesimal fields and the hour angle of right ascension.
inline constexpr double MINUTES_PER_UNIT = 60.0;
inline constexpr double SECONDS_PER_UNIT = 3600.0;
inline constexpr double DEGREES_PER_HOUR = 15.0;

/// Calendar date to Julian date (Meeus, Astronomical Algorithms, ch. 7).
inline constexpr int MONTHS_PER_YEAR = 12;
inline constexpr int YEARS_PER_CENTURY = 100;
inline constexpr int CENTURIES_PER_LEAP_CENTURY = 4;
inline constexpr int MEEUS_YEAR_OFFSET = 4716;
inline constexpr double JULIAN_YEAR_DAYS = 365.25;
inline constexpr double MEEUS_MONTH_DAYS = 30.6001;
inline constexpr double MEEUS_JD_OFFSET = 1524.5;

}  // namespace astdyn::io::mpc80

#endif  // ASTDYN_IO_MPC_FORMAT_HPP
