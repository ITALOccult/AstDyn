/**
 * @file TimeArithmetic.hpp
 * @brief Julian date conversions and arithmetic on MJD values.
 */
#ifndef ASTDYN_TIME_TIME_ARITHMETIC_HPP
#define ASTDYN_TIME_TIME_ARITHMETIC_HPP

#include "astdyn/core/Constants.hpp"
#include "astdyn/time/TimeConstants.hpp"

namespace astdyn::time {

/**
 * @brief Convert Modified Julian Date to Julian Date
 *
 * @param mjd Modified Julian Date
 * @return Julian Date
 */
inline double mjd_to_jd(double mjd) { return mjd + MJD_ZERO_JD; }

/**
 * @brief Convert Julian Date to Modified Julian Date
 *
 * @param jd Julian Date
 * @return Modified Julian Date
 */
inline double jd_to_mjd(double jd) { return jd - MJD_ZERO_JD; }

/**
 * @brief Compute time difference in days
 *
 * @param mjd1 First time (MJD)
 * @param mjd2 Second time (MJD)
 * @return Time difference in days (mjd2 - mjd1)
 */
inline double time_difference_days(double mjd1, double mjd2) {
    return mjd2 - mjd1;
}

/**
 * @brief Compute time difference in seconds
 *
 * @param mjd1 First time (MJD)
 * @param mjd2 Second time (MJD)
 * @return Time difference in seconds (mjd2 - mjd1)
 */
inline double time_difference_seconds(double mjd1, double mjd2) {
    return (mjd2 - mjd1) * constants::SECONDS_PER_DAY;
}

/**
 * @brief Add seconds to MJD
 *
 * @param mjd Original MJD
 * @param seconds Seconds to add
 * @return New MJD
 */
inline double add_seconds(double mjd, double seconds) {
    return mjd + seconds / constants::SECONDS_PER_DAY;
}

/**
 * @brief Add days to MJD
 *
 * @param mjd Original MJD
 * @param days Days to add
 * @return New MJD
 */
inline double add_days(double mjd, double days) { return mjd + days; }

/**
 * @brief Compute Julian centuries since J2000.0
 *
 * Used for many astronomical computations.
 * T = (JD - 2451545.0) / 36525.0
 *
 * @param jd Julian Date
 * @return Julian centuries since J2000.0
 */
inline double julian_centuries_j2000(double jd) {
    return (jd - constants::JD2000) / constants::DAYS_PER_CENTURY;
}

/**
 * @brief Compute Julian centuries since J2000.0 from MJD
 *
 * @param mjd Modified Julian Date
 * @return Julian centuries since J2000.0
 */
inline double mjd_to_julian_centuries(double mjd) {
    return julian_centuries_j2000(mjd_to_jd(mjd));
}

}  // namespace astdyn::time

#endif  // ASTDYN_TIME_TIME_ARITHMETIC_HPP
