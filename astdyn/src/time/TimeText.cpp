/**
 * @file TimeText.cpp
 * @brief ISO 8601 dates, formatted MJDs and the current time.
 */

#include <astdyn/time/TimeScale.hpp>
#include <chrono>
#include <iomanip>
#include <istream>
#include <sstream>

#include "TimeScaleConstants.hpp"

namespace astdyn::time {
namespace {

using namespace day_clock;

/// Calendar date and fraction of day read from text.
struct CalendarInstant {
    int year;
    int month;
    int day;
    double fraction;
};

/// Clock fields of a fraction of day.
struct ClockTime {
    int hours;
    int minutes;
    double seconds;
};

double clock_fraction(std::istream& fields) {
    int hour = 0;
    int minute = 0;
    double second = 0.0;
    char separator;
    // The clock part is optional: what cannot be read stays at zero.
    fields >> separator >> hour >> separator >> minute >> separator >> second;
    return (hour + minute / MINUTES_PER_HOUR + second / SECONDS_PER_HOUR) /
           HOURS_PER_DAY;
}

std::optional<CalendarInstant> read_iso_instant(const std::string& text) {
    std::istringstream fields(text);
    CalendarInstant instant;
    char separator;
    fields >> instant.year >> separator >> instant.month >> separator >>
        instant.day;
    if (fields.fail()) return std::nullopt;
    instant.fraction = clock_fraction(fields);
    return instant;
}

double mjd_in_scale(double mjd_utc, TimeScale time_scale) {
    switch (time_scale) {
        case TimeScale::TT:
            return utc_to_tt(mjd_utc);
        case TimeScale::TDB:
            return utc_to_tdb(mjd_utc);
        case TimeScale::UT1:
            return utc_to_ut1(mjd_utc);
        default:
            return mjd_utc;
    }
}

/// UTC MJD of a clock reading, to the second.
double mjd_of(std::chrono::system_clock::time_point instant) {
    const auto seconds = std::chrono::duration_cast<std::chrono::seconds>(
                             instant.time_since_epoch())
                             .count();
    return UNIX_EPOCH_MJD + seconds / constants::SECONDS_PER_DAY;
}

ClockTime clock_of(double fraction) {
    const double hours_fraction = fraction * HOURS_PER_DAY;
    const int hours = static_cast<int>(hours_fraction);
    const double minutes_fraction = (hours_fraction - hours) * MINUTES_PER_HOUR;
    const int minutes = static_cast<int>(minutes_fraction);
    return {hours, minutes, (minutes_fraction - minutes) * SECONDS_PER_MINUTE};
}

}  // namespace

std::optional<double> parse_time_string(const std::string& time_string,
                                        TimeScale time_scale) {
    const auto instant = read_iso_instant(time_string);
    if (!instant) return std::nullopt;
    const double mjd = calendar_to_mjd(instant->year, instant->month,
                                       instant->day, instant->fraction);
    // Text dates are UTC; UT1 is not offered here and returns UTC.
    if (time_scale == TimeScale::UT1) return mjd;
    return mjd_in_scale(mjd, time_scale);
}

std::string format_time(double mjd, TimeScale /*time_scale*/,
                        const std::string& /*format*/) {
    const auto [year, month, day, fraction] = mjd_to_calendar(mjd);
    const ClockTime clock = clock_of(fraction);
    std::ostringstream text;
    text << std::setfill('0') << std::setw(YEAR_WIDTH) << year << "-"
         << std::setw(2) << month << "-" << std::setw(2) << day << " "
         << std::setw(2) << clock.hours << ":" << std::setw(2) << clock.minutes
         << ":" << std::fixed << std::setprecision(SECONDS_DECIMALS)
         << std::setw(SECONDS_WIDTH) << clock.seconds;
    return text.str();
}

double now(TimeScale time_scale) {
    return mjd_in_scale(mjd_of(std::chrono::system_clock::now()), time_scale);
}

}  // namespace astdyn::time
