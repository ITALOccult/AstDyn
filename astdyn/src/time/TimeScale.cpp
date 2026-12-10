/**
 * @file TimeScale.cpp
 * @brief Conversions between TAI, TT, TDB and GPS time.
 */

#include <astdyn/time/TimeScale.hpp>
#include <cmath>

#include "TimeScaleConstants.hpp"

namespace astdyn::time {

double tai_to_tt(double mjd_tai) {
    return mjd_tai + TT_MINUS_TAI / constants::SECONDS_PER_DAY;
}

double tt_to_tai(double mjd_tt) {
    return mjd_tt - TT_MINUS_TAI / constants::SECONDS_PER_DAY;
}

double utc_to_tt(double mjd_utc) { return tai_to_tt(utc_to_tai(mjd_utc)); }

double tt_to_utc(double mjd_tt) { return tai_to_utc(tt_to_tai(mjd_tt)); }

double tt_to_tdb(double mjd_tt) {
    const double centuries = julian_centuries_j2000(mjd_to_jd(mjd_tt));
    const double earth_mean_anomaly_rad =
        constants::DEG_TO_RAD *
        (tdb::MEAN_ANOMALY_DEG + tdb::MEAN_ANOMALY_RATE_DEG * centuries);
    const double tdb_minus_tt_s =
        tdb::ANNUAL_TERM_S * std::sin(earth_mean_anomaly_rad) +
        tdb::SEMIANNUAL_TERM_S * std::sin(2.0 * earth_mean_anomaly_rad);
    return mjd_tt + tdb_minus_tt_s / constants::SECONDS_PER_DAY;
}

double tdb_to_tt(double mjd_tdb) {
    double mjd_tt = mjd_tdb;
    for (int iteration = 0; iteration < tdb::MAX_INVERSE_ITERATIONS;
         ++iteration) {
        const double error_days = mjd_tdb - tt_to_tdb(mjd_tt);
        if (std::abs(error_days) < tdb::INVERSE_TOLERANCE_DAYS) break;
        mjd_tt += error_days;
    }
    return mjd_tt;
}

double tai_to_gps(double mjd_tai) {
    return mjd_tai + GPS_MINUS_TAI / constants::SECONDS_PER_DAY;
}

double gps_to_tai(double mjd_gps) {
    return mjd_gps - GPS_MINUS_TAI / constants::SECONDS_PER_DAY;
}

}  // namespace astdyn::time
