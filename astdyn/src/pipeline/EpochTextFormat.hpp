/**
 * @file EpochTextFormat.hpp
 * @brief Limits and prefixes of the epochs written on the command line.
 */
#ifndef ASTDYN_PIPELINE_EPOCH_TEXT_FORMAT_HPP
#define ASTDYN_PIPELINE_EPOCH_TEXT_FORMAT_HPP

#include <string_view>

namespace astdyn::pipeline::epoch_text {

inline constexpr std::string_view JD_PREFIX = "jd:";
inline constexpr std::string_view MJD_PREFIX = "mjd:";

/// A bare number at least this large is a Julian date, otherwise an MJD.
inline constexpr double SMALLEST_JULIAN_DATE = 2400000.0;

/// "1-2-3" and shorter with a dash are not calendar dates: "2026-1-1" is.
inline constexpr std::size_t MIN_CALENDAR_LENGTH = 8;

/// Time of day "hh:mm[:ss.s]": 24:00 is accepted, and a leap second.
inline constexpr double HOURS_PER_DAY = 24.0;
inline constexpr double MINUTES_PER_HOUR = 60.0;
inline constexpr double SECONDS_PER_HOUR = 3600.0;
inline constexpr double SECONDS_LIMIT = 61.0;

}  // namespace astdyn::pipeline::epoch_text

#endif  // ASTDYN_PIPELINE_EPOCH_TEXT_FORMAT_HPP
