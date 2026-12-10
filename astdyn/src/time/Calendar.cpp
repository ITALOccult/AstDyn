/**
 * @file Calendar.cpp
 * @brief Gregorian calendar <-> MJD, Fliegel & van Flandern (1968).
 */

#include <astdyn/time/TimeScale.hpp>
#include <cmath>

#include "TimeScaleConstants.hpp"

namespace astdyn::time {
namespace {

using namespace fliegel;

/// Remainder and count of one step of the calendar cycles.
struct CycleStep {
    int remainder;
    int cycles;
};

struct CivilDay {
    int day_number;
    double fraction;
};

struct CalendarDate {
    int year;
    int month;
    int day;
};

/// Calendar year and month counted from March.
struct MarchDate {
    int year;
    int month;
};

CivilDay civil_day_of(double mjd) {
    // The algorithm wants the Julian Day Number of the CIVIL day: JD starts at
    // noon, so truncating jd gave the previous day for every instant before
    // noon UT, and patching that with day+1 produced dates like 32 October.
    const double jd_plus_half = mjd_to_jd(mjd) + HALF_DAY;
    const double julian_day_number = std::floor(jd_plus_half);
    return {static_cast<int>(julian_day_number),
            jd_plus_half - julian_day_number};
}

CycleStep four_century_cycles(int day_number) {
    const int shifted = day_number + JDN_SHIFT;
    const int cycles = (QUARTER_DIVISOR * shifted) / DAYS_PER_400_YEARS;
    return {shifted - (DAYS_PER_400_YEARS * cycles + CYCLE_ROUNDING) /
                          QUARTER_DIVISOR,
            cycles};
}

CycleStep years_in_cycle(int remainder) {
    const int years =
        (YEAR_SCALE * (remainder + 1)) / SCALED_DAYS_PER_4000_YEARS;
    return {
        remainder - (DAYS_PER_4_YEARS * years) / QUARTER_DIVISOR + DAY_SHIFT,
        years};
}

CalendarDate date_of(const CycleStep& centuries, const CycleStep& years) {
    const int month_index = (MONTH_SCALE * years.remainder) / SCALED_MONTH_DAYS;
    const int day =
        years.remainder - (SCALED_MONTH_DAYS * month_index) / MONTH_SCALE;
    const int year_carry = month_index / MONTH_YEAR_DIVISOR;
    return {YEARS_PER_CENTURY * (centuries.cycles - CENTURY_SHIFT) +
                years.cycles + year_carry,
            month_index + 2 - MONTHS_PER_YEAR * year_carry, day};
}

MarchDate march_date_of(int year, int month) {
    const int january_shift = (MARCH_SHIFT - month) / MONTHS_PER_YEAR;
    return {year + YEAR_SHIFT - january_shift,
            month + MONTHS_PER_YEAR * january_shift - MONTH_SHIFT};
}

int julian_day_number(const MarchDate& date, int day) {
    const int y = date.year;
    return day +
           (MONTH_DAYS_NUMERATOR * date.month + 2) / MONTH_DAYS_DENOMINATOR +
           DAYS_PER_YEAR * y + y / QUARTER_DIVISOR - y / YEARS_PER_CENTURY +
           y / YEARS_PER_400 - JDN_OFFSET;
}

}  // namespace

std::tuple<int, int, int, double> mjd_to_calendar(double mjd) {
    const CivilDay civil = civil_day_of(mjd);
    const CycleStep centuries = four_century_cycles(civil.day_number);
    const CalendarDate date =
        date_of(centuries, years_in_cycle(centuries.remainder));
    return std::make_tuple(date.year, date.month, date.day, civil.fraction);
}

double calendar_to_mjd(int year, int month, int day, double fraction) {
    const int jdn = julian_day_number(march_date_of(year, month), day);
    const double jd = jdn - HALF_DAY + fraction;
    return jd_to_mjd(jd);
}

}  // namespace astdyn::time
