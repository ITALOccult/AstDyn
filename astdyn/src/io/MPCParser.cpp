/**
 * @file MPCParser.cpp
 * @brief MPC 80-column observation parser.
 */

#include "astdyn/io/MPCParser.hpp"

#include "astdyn/io/MPCFormat.hpp"
#include "astdyn/time/TimeConstants.hpp"

#include <cctype>
#include <cmath>
#include <optional>
#include <sstream>
#include <stdexcept>

namespace astdyn::io {
namespace {

using namespace mpc80;

std::string field(const std::string& line, Column column) {
    return line.substr(column.start, column.width);
}

/// @p text as a number, or nothing when it does not hold one.
std::optional<double> number_in(const std::string& text) {
    try {
        return std::stod(text);
    } catch (const std::logic_error&) {
        return std::nullopt;
    }
}

struct CalendarDate {
    int year = 0;
    int month = 0;
    double day = 0.0;
};

/// "2004 03 15.12345"
std::optional<CalendarDate> numeric_date(const std::string& text) {
    CalendarDate date;
    std::stringstream stream(text);
    if (!(stream >> date.year >> date.month >> date.day)) return std::nullopt;
    return date;
}

std::optional<int> packed_century_first_year(char letter) {
    for (const auto& century : PACKED_CENTURIES)
        if (century.letter == letter) return century.first_year;
    return std::nullopt;
}

/// "K04 03 15.12345"
std::optional<CalendarDate> packed_date(const std::string& text) {
    const auto first_year = packed_century_first_year(text[0]);
    if (!first_year) return std::nullopt;
    try {
        return CalendarDate{*first_year + std::stoi(field(text, PACKED_YEAR)),
                            std::stoi(field(text, PACKED_MONTH)),
                            std::stod(text.substr(PACKED_DAY_START))};
    } catch (const std::logic_error&) {
        return std::nullopt;
    }
}

double julian_date(CalendarDate date) {
    int y = date.year, m = date.month;
    if (m <= 2) {
        y -= 1;
        m += MONTHS_PER_YEAR;
    }
    const int century = y / YEARS_PER_CENTURY;
    const int gregorian_days =
        2 - century + (century / CENTURIES_PER_LEAP_CENTURY);
    return std::floor(JULIAN_YEAR_DAYS * (y + MEEUS_YEAR_OFFSET)) +
           std::floor(MEEUS_MONTH_DAYS * (m + 1)) + date.day + gregorian_days -
           MEEUS_JD_OFFSET;
}

/// Degrees (or hours) from "DD MM SS.ss" parts.
double sexagesimal(double units, double minutes, double seconds) {
    return units + minutes / MINUTES_PER_UNIT + seconds / SECONDS_PER_UNIT;
}

}  // namespace

observations::OpticalObservation MPCParser::parse_line(
    const std::string& line) {
    observations::OpticalObservation obs = {};
    if (line.size() < LINE_LENGTH) return obs;
    obs.object_designation = field(line, DESIGNATION);
    obs.observatory_code = field(line, OBSERVATORY);
    obs.time = parse_date(field(line, DATE));
    obs.ra = parse_ra(field(line, RIGHT_ASCENSION));
    obs.dec = parse_dec(field(line, DECLINATION));
    obs.magnitude = number_in(field(line, MAGNITUDE));
    return obs;
}

std::vector<observations::OpticalObservation> MPCParser::parse_file(
    const std::string& content) {
    std::vector<observations::OpticalObservation> results;
    std::stringstream ss(content);
    std::string line;
    while (std::getline(ss, line)) {
        if (line.size() < LINE_LENGTH) continue;
        if (line[NOTE2_COLUMN] == SATELLITE_OFFSET_NOTE) continue;
        results.push_back(parse_line(line));
    }
    return results;
}

time::EpochUTC MPCParser::parse_date(const std::string& date_str) {
    if (date_str.empty()) return {};
    const bool is_numeric_year =
        std::isdigit(static_cast<unsigned char>(date_str[0]));
    const auto date =
        is_numeric_year ? numeric_date(date_str) : packed_date(date_str);
    if (!date) return {};
    return time::EpochUTC::from_mjd(julian_date(*date) - time::MJD_ZERO_JD);
}

astrometry::RightAscension MPCParser::parse_ra(const std::string& ra_str) {
    std::stringstream ss(ra_str);
    double h = 0, m = 0, s = 0;
    // Trailing or malformed text gives the default (zero) right ascension.
    if (!(ss >> h >> m >> s)) return astrometry::RightAscension();
    const double ra_deg = sexagesimal(h, m, s) * DEGREES_PER_HOUR;
    return astrometry::RightAscension(astrometry::Angle::from_deg(ra_deg));
}

astrometry::Declination MPCParser::parse_dec(const std::string& dec_str) {
    // "+DD MM SS.ss": the sign is read by hand, a stream would take "- 00"
    // apart and lose it for declinations between -1 and 0 degrees.
    const size_t sign_at = dec_str.find_first_not_of(' ');
    if (sign_at == std::string::npos) return astrometry::Declination();
    const double sign = dec_str[sign_at] == '-' ? -1.0 : 1.0;
    std::string unsigned_text = dec_str;
    if (unsigned_text[sign_at] == '+' || unsigned_text[sign_at] == '-')
        unsigned_text[sign_at] = ' ';
    std::stringstream ss(unsigned_text);
    double d = 0, m = 0, s = 0;
    if (!(ss >> d >> m >> s)) return astrometry::Declination();
    const double dec_deg = sign * sexagesimal(d, m, s);
    return astrometry::Declination(astrometry::Angle::from_deg(dec_deg));
}

}  // namespace astdyn::io
