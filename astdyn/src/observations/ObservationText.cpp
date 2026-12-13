#include "ObservationText.hpp"

#include <sstream>
#include <stdexcept>

#include "ObservationReaderConstants.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::observations::text {

using namespace reader;

namespace {

/// Three sexagesimal fields: hours or degrees, minutes, seconds.
struct Sexagesimal {
    double units = 0.0;
    double minutes = 0.0;
    double seconds = 0.0;
};

// Reduced-precision positions stop at the minutes, whole ("+07 41" is
// 7 deg 41') or with decimals ("14 18.5" is 14h 18m 30s): reading whole
// minutes took the decimals for seconds, up to 13.5' of right ascension.
Sexagesimal read_sexagesimal(const std::string& text, const char* what) {
    std::istringstream in(text);
    Sexagesimal value;
    if (!(in >> value.units >> value.minutes))
        throw std::runtime_error(std::string("Unreadable ") + what + ": '" +
                                 text + "'");
    if (!(in >> value.seconds)) value.seconds = 0.0;
    return value;
}

}  // namespace

CalendarDay read_calendar_day(const std::string& date_str) {
    std::istringstream iss(date_str);
    CalendarDay date;
    if (!(iss >> date.year >> date.month >> date.day))
        throw std::runtime_error("Unreadable date: '" + date_str + "'");
    return date;
}

time::EpochUTC utc_of(const CalendarDay& date) {
    int day_int = static_cast<int>(date.day);
    double fraction = date.day - day_int;
    double mjd =
        time::calendar_to_mjd(date.year, date.month, day_int, fraction);
    return time::EpochUTC::from_mjd(mjd);
}

astrometry::RightAscension right_ascension_of(const std::string& ra_str) {
    const Sexagesimal ra = read_sexagesimal(ra_str, "right ascension");
    const double ra_deg = ra.units * DEG_PER_HOUR +
                          ra.minutes * DEG_PER_TIME_MINUTE +
                          ra.seconds * DEG_PER_TIME_SECOND;
    return astrometry::RightAscension(astrometry::Angle::from_deg(ra_deg));
}

astrometry::Declination declination_of(const std::string& dec_str) {
    const Sexagesimal dec = read_sexagesimal(dec_str.substr(1), "declination");
    double dec_deg = dec.units + dec.minutes / ARCMIN_PER_DEG +
                     dec.seconds / ARCSEC_PER_DEG;
    if (dec_str[0] == '-') dec_deg = -dec_deg;
    return astrometry::Declination(astrometry::Angle::from_deg(dec_deg));
}

std::map<std::string, ObservationSet> group_by_object(
    const std::vector<OpticalObservation>& observations) {
    std::map<std::string, ObservationSet> grouped;
    for (const auto& opt_obs : observations) {
        std::string desig = opt_obs.object_designation;
        if (grouped.find(desig) == grouped.end())
            grouped[desig].object_designation = desig;
        Observation obs;
        obs.type = ObservationType::OPTICAL_RA_DEC;
        obs.optical = opt_obs;
        grouped[desig].addObservation(obs);
    }
    for (auto& pair : grouped) pair.second.sortByTime();
    return grouped;
}

}  // namespace astdyn::observations::text
