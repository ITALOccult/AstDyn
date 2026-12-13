#pragma once
/// Fields shared by the MPC and .rwo readers: sexagesimal angles, calendar
/// dates, observations grouped by object.

#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations::text {

/// "YYYY MM DD.ddddd" as read; not validated.
struct CalendarDay {
    int year;
    int month;
    double day;
};

/// Throws when the three fields cannot be read.
CalendarDay read_calendar_day(const std::string& date_str);

/// UTC epoch of a calendar day with fraction.
time::EpochUTC utc_of(const CalendarDay& date);

/// "HH MM SS.sss" or, without seconds, "HH MM.mm"; throws without HH MM.
astrometry::RightAscension right_ascension_of(const std::string& ra_str);

/// "sDD MM SS.ss" or, without seconds, "sDD MM.mm"; throws without DD MM.
astrometry::Declination declination_of(const std::string& dec_str);

/// Observation sets by designation, each sorted by time.
std::map<std::string, ObservationSet> group_by_object(
    const std::vector<OpticalObservation>& observations);

/// Reader::readStream of the file; throws when it cannot be opened.
template <typename Reader>
std::vector<OpticalObservation> read_file(const std::string& filepath) {
    std::ifstream file(filepath);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file: " + filepath);
    }
    return Reader::readStream(file);
}

}  // namespace astdyn::observations::text
