/**
 * @file InputsEpoch.cpp
 * @brief Phase 1: the epoch of a command-line option as a Julian date.
 */
#include "astdyn/pipeline/Inputs.hpp"

#include "EpochTextFormat.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <locale>
#include <optional>
#include <sstream>
#include <stdexcept>

namespace astdyn::pipeline {

namespace {

using namespace epoch_text;

std::string trimmed(const std::string& text) {
    const auto first = text.find_first_not_of(" \t");
    if (first == std::string::npos) return {};
    const auto last = text.find_last_not_of(" \t");
    return text.substr(first, last - first + 1);
}

struct TimeOfDay {
    int hours = -1;
    int minutes = -1;
    double seconds = 0.0;
};

bool is_within_day(const TimeOfDay& time) {
    const bool has_hour = time.hours >= 0 && time.hours <= HOURS_PER_DAY;
    const bool has_minute =
        time.minutes >= 0 && time.minutes < MINUTES_PER_HOUR;
    return has_hour && has_minute && time.seconds >= 0.0 &&
           time.seconds < SECONDS_LIMIT;
}

/// The time written as "hh:mm[:ss.s]"; none for any other text.
std::optional<TimeOfDay> read_time_of_day(const std::string& text) {
    std::string normalized = text;
    for (char& character : normalized) {
        if (character == ':') character = ' ';
    }
    std::istringstream stream(normalized);
    stream.imbue(std::locale::classic());
    TimeOfDay time;
    stream >> time.hours >> time.minutes;
    if (!(stream >> time.seconds)) time.seconds = 0.0;
    if (!is_within_day(time)) return std::nullopt;
    return time;
}

/// "hh:mm[:ss.s]" -> fraction of day; throws on a malformed time.
double time_of_day_fraction(const std::string& text,
                            const std::string& specification) {
    const auto time = read_time_of_day(text);
    if (!time)
        throw std::runtime_error("epoch '" + specification +
                                 "': invalid time of day '" + text + "'");
    return (time->hours + time->minutes / MINUTES_PER_HOUR +
            time->seconds / SECONDS_PER_HOUR) /
           HOURS_PER_DAY;
}

bool is_calendar_text(const std::string& specification) {
    const bool has_dashes = specification.find('-') != std::string::npos &&
                            specification.size() >= MIN_CALENDAR_LENGTH;
    return has_dashes || specification.find(' ') != std::string::npos;
}

/// A calendar date and the fraction of day of its time, if any.
struct DateAndTime {
    std::string date_part;
    double day_fraction = 0.0;
};

/// "2026-12-24 12:00" or "2026-12-24T12:00:00": the time must not be
/// dropped.
DateAndTime split_time_of_day(const std::string& specification) {
    const std::size_t colon = specification.find(':');
    if (colon == std::string::npos) return {specification, 0.0};
    const std::size_t separator = specification.find_last_of(" T", colon);
    if (separator == std::string::npos)
        throw std::runtime_error("epoch '" + specification +
                                 "': time of day without a date");
    return {specification.substr(0, separator),
            time_of_day_fraction(specification.substr(separator + 1),
                                 specification)};
}

/// "yyyy-mm-dd[.d]" (or with '/' or ' ') plus a fraction of day.
std::optional<double> date_to_jd(DateAndTime date_time) {
    for (char& character : date_time.date_part) {
        if (character == '-' || character == '/') character = ' ';
    }
    std::istringstream stream(date_time.date_part);
    stream.imbue(std::locale::classic());
    int year = 0, month = 0;
    double day = 1.0;
    stream >> year >> month >> day;
    if (year <= 0 || month <= 0) return std::nullopt;
    const int whole_day = static_cast<int>(day);
    return time::mjd_to_jd(time::calendar_to_mjd(
        year, month, whole_day, day - whole_day + date_time.day_fraction));
}

std::optional<double> calendar_to_jd(const std::string& specification) {
    if (!is_calendar_text(specification)) return std::nullopt;
    return date_to_jd(split_time_of_day(specification));
}

bool starts_with(const std::string& text, std::string_view prefix) {
    return text.rfind(prefix, 0) == 0;
}

}  // namespace

double parse_epoch_to_jd(const std::string& specification_in) {
    const std::string specification = trimmed(specification_in);
    if (specification.empty()) return 0.0;
    if (starts_with(specification, JD_PREFIX))
        return std::stod(specification.substr(JD_PREFIX.size()));
    if (starts_with(specification, MJD_PREFIX))
        return time::mjd_to_jd(
            std::stod(specification.substr(MJD_PREFIX.size())));
    if (const auto jd = calendar_to_jd(specification)) return *jd;
    const double value = std::stod(specification);
    return (value >= SMALLEST_JULIAN_DATE) ? value : time::mjd_to_jd(value);
}

}  // namespace astdyn::pipeline
