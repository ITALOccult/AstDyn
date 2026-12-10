#include "ObservationText.hpp"

#include <sstream>
#include <stdexcept>

#include "ObservationReaderConstants.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::observations::text {

using namespace reader;

namespace {

// Reduced-precision positions omit the seconds: "+07 41" is 7 deg 41'.
double optional_seconds(std::istream& in) {
    double seconds = 0.0;
    if (!(in >> seconds)) return 0.0;
    return seconds;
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
    std::istringstream iss(ra_str);
    int hours, minutes;
    if (!(iss >> hours >> minutes))
        throw std::runtime_error("Unreadable right ascension: '" + ra_str +
                                 "'");
    const double seconds = optional_seconds(iss);
    double ra_deg = hours * DEG_PER_HOUR + minutes * DEG_PER_TIME_MINUTE +
                    seconds * DEG_PER_TIME_SECOND;
    return astrometry::RightAscension(astrometry::Angle::from_deg(ra_deg));
}

astrometry::Declination declination_of(const std::string& dec_str) {
    char sign = dec_str[0];
    std::istringstream iss(dec_str.substr(1));
    int degrees, minutes;
    if (!(iss >> degrees >> minutes))
        throw std::runtime_error("Unreadable declination: '" + dec_str + "'");
    const double seconds = optional_seconds(iss);
    double dec_deg =
        degrees + minutes / ARCMIN_PER_DEG + seconds / ARCSEC_PER_DEG;
    if (sign == '-') dec_deg = -dec_deg;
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
