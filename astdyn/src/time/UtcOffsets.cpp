/**
 * @file UtcOffsets.cpp
 * @brief TAI - UTC: leap seconds, 1961-1971 rate offsets, Delta T before 1961.
 */

#include <astdyn/time/TimeScale.hpp>

#include "TimeScaleConstants.hpp"

namespace astdyn::time {
namespace {

using namespace delta_t;

double delta_t_since_1941(double year) {
    const double t = year - MODERN_ORIGIN_YEAR;
    return MODERN_C0 + MODERN_C1 * t - t * t / MODERN_D2 +
           t * t * t / MODERN_D3;
}

double delta_t_since_1920(double year) {
    const double t = year - YEAR_1920;
    return E1920_C0 + t * (E1920_C1 + t * (E1920_C2 + t * E1920_C3));
}

double delta_t_since_1900(double year) {
    const double t = year - YEAR_1900;
    return E1900_C0 +
           t * (E1900_C1 + t * (E1900_C2 + t * (E1900_C3 - t * E1900_C4)));
}

double delta_t_since_1860(double year) {
    const double t = year - YEAR_1860;
    return E1860_C0 +
           t * (E1860_C1 +
                t * (E1860_C2 +
                     t * (E1860_C3 + t * (E1860_C4 + t / E1860_D5))));
}

/// TT - UT before 1961, for observation times that were recorded in UT.
double delta_t_seconds(double year) {
    if (year >= MODERN_START_YEAR) return delta_t_since_1941(year);
    if (year >= YEAR_1920) return delta_t_since_1920(year);
    if (year >= YEAR_1900) return delta_t_since_1900(year);
    if (year >= YEAR_1860) return delta_t_since_1860(year);
    return BEFORE_1860_S;
}

double rubber_utc_offset_seconds(double mjd_utc) {
    const utc::RubberSegment* segment = &utc::RUBBER_SEGMENTS[0];
    for (const auto& candidate : utc::RUBBER_SEGMENTS)
        if (mjd_utc >= candidate.start_mjd) segment = &candidate;
    return segment->offset_s +
           (mjd_utc - segment->base_mjd) * segment->rate_s_per_day;
}

}  // namespace

double utc_to_tai(double mjd_utc, int leap_seconds) {
    return mjd_utc + leap_seconds / constants::SECONDS_PER_DAY;
}

double tai_to_utc(double mjd_tai, int leap_seconds) {
    return mjd_tai - leap_seconds / constants::SECONDS_PER_DAY;
}

double tai_minus_utc_seconds(double mjd_utc) {
    if (mjd_utc >= utc::MJD_1972) return get_leap_seconds(mjd_utc);
    if (mjd_utc >= utc::MJD_1961) return rubber_utc_offset_seconds(mjd_utc);
    const double year = utc::J2000_YEAR +
                        (mjd_utc - utc::MJD_J2000) / utc::DAYS_PER_JULIAN_YEAR;
    return delta_t_seconds(year) - TT_MINUS_TAI;
}

double utc_to_tai(double mjd_utc) {
    return mjd_utc +
           tai_minus_utc_seconds(mjd_utc) / constants::SECONDS_PER_DAY;
}

double tai_to_utc(double mjd_tai) {
    double mjd_utc = mjd_tai;
    for (int k = 0; k < utc::INVERSE_ITERATIONS; ++k)
        mjd_utc = mjd_tai -
                  tai_minus_utc_seconds(mjd_utc) / constants::SECONDS_PER_DAY;
    return mjd_utc;
}

}  // namespace astdyn::time
