/**
 * @file TimeScale.cpp
 * @brief Implementation of time scale conversions
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 */

#include <iostream>
#include <cstdlib>
#include <astdyn/time/TimeScale.hpp>
#include <cmath>
#include <chrono>
#include <sstream>
#include <iomanip>
#include <fstream>
#include <map>

namespace astdyn {
namespace time {

// Static data for leap seconds
static std::map<double, int> leap_second_table;
static bool leap_seconds_loaded = false;

// ============================================================================
// Julian Date Conversions
// ============================================================================

std::tuple<int, int, int, double> mjd_to_calendar(double mjd) {
    // The algorithm wants the Julian Day Number of the CIVIL day: JD starts at
    // noon, so truncating jd gave the previous day for every instant before
    // noon UT, and patching that with day+1 produced dates like 32 October.
    const double jd_plus_half = mjd_to_jd(mjd) + 0.5;
    const double julian_day_number = std::floor(jd_plus_half);
    const double fraction = jd_plus_half - julian_day_number;

    // Algorithm from Fliegel and van Flandern (1968)
    int l = static_cast<int>(julian_day_number) + 68569;
    int n = (4 * l) / 146097;
    l = l - (146097 * n + 3) / 4;
    int i = (4000 * (l + 1)) / 1461001;
    l = l - (1461 * i) / 4 + 31;
    int j = (80 * l) / 2447;
    int day = l - (2447 * j) / 80;
    l = j / 11;
    int month = j + 2 - 12 * l;
    int year = 100 * (n - 49) + i + l;

    return std::make_tuple(year, month, day, fraction);
}

double calendar_to_mjd(int year, int month, int day, double fraction) {
    // Algorithm from Fliegel and van Flandern (1968)
    int a = (14 - month) / 12;
    int y = year + 4800 - a;
    int m = month + 12 * a - 3;

    int jdn =
        day + (153 * m + 2) / 5 + 365 * y + y / 4 - y / 100 + y / 400 - 32045;
    double jd = jdn - 0.5 + fraction;

    return jd_to_mjd(jd);
}

// ============================================================================
// Time Scale Conversions
// ============================================================================

double utc_to_tai(double mjd_utc, int leap_seconds) {
    return mjd_utc + leap_seconds / constants::SECONDS_PER_DAY;
}

double tai_to_utc(double mjd_tai, int leap_seconds) {
    return mjd_tai - leap_seconds / constants::SECONDS_PER_DAY;
}

namespace {

constexpr double MJD_1972 = 41317.0;  // integer leap seconds from here
constexpr double MJD_1961 = 37300.0;  // UTC starts, with rate offsets
constexpr double DAYS_PER_JULIAN_YEAR = 365.25;
constexpr double MJD_J2000 = 51544.5;

/// 1961-1971 UTC: TAI-UTC = offset + (MJD - base) * rate  (USNO tai-utc.dat).
struct UtcRubberSegment {
    double start_mjd, offset_s, base_mjd, rate_s_per_day;
};
constexpr UtcRubberSegment kUtc1961to1972[] = {
    {37300.0, 1.4228180, 37300.0, 0.0012960},
    {37512.0, 1.3728180, 37300.0, 0.0012960},
    {37665.0, 1.8458580, 37665.0, 0.0011232},
    {38334.0, 1.9458580, 37665.0, 0.0011232},
    {38395.0, 3.2401300, 38761.0, 0.0012960},
    {38486.0, 3.3401300, 38761.0, 0.0012960},
    {38639.0, 3.4401300, 38761.0, 0.0012960},
    {38761.0, 3.5401300, 38761.0, 0.0012960},
    {38820.0, 3.6401300, 38761.0, 0.0012960},
    {38942.0, 3.7401300, 38761.0, 0.0012960},
    {39004.0, 3.8401300, 38761.0, 0.0012960},
    {39126.0, 4.3131700, 39126.0, 0.0025920},
    {39887.0, 4.2131700, 39126.0, 0.0025920},
};

/// TT - UT before 1961 (Espenak & Meeus polynomials), for observation times
/// that were recorded in UT.
double delta_t_seconds(double year) {
    if (year >= 1941.0) {
        const double t = year - 1950.0;
        return 29.07 + 0.407 * t - t * t / 233.0 + t * t * t / 2547.0;
    }
    if (year >= 1920.0) {
        const double t = year - 1920.0;
        return 21.20 + t * (0.84493 + t * (-0.0761 + t * 0.0020936));
    }
    if (year >= 1900.0) {
        const double t = year - 1900.0;
        return -2.79 + t * (1.494119 +
                            t * (-0.0598939 + t * (0.0061966 - t * 0.000197)));
    }
    if (year >= 1860.0) {
        const double t = year - 1860.0;
        return 7.62 +
               t * (0.5737 +
                    t * (-0.251754 + t * (0.01680668 +
                                          t * (-0.0004473624 + t / 233174.0))));
    }
    return 13.7;  // ~1800-1860: older positions carry arcsecond errors anyway
}

}  // namespace

double tai_minus_utc_seconds(double mjd_utc) {
    if (mjd_utc >= MJD_1972) return get_leap_seconds(mjd_utc);
    if (mjd_utc >= MJD_1961) {
        const UtcRubberSegment* seg = &kUtc1961to1972[0];
        for (const auto& s : kUtc1961to1972)
            if (mjd_utc >= s.start_mjd) seg = &s;
        return seg->offset_s + (mjd_utc - seg->base_mjd) * seg->rate_s_per_day;
    }
    const double year = 2000.0 + (mjd_utc - MJD_J2000) / DAYS_PER_JULIAN_YEAR;
    return delta_t_seconds(year) - TT_MINUS_TAI;
}

double utc_to_tai(double mjd_utc) {
    return mjd_utc +
           tai_minus_utc_seconds(mjd_utc) / constants::SECONDS_PER_DAY;
}

double tai_to_utc(double mjd_tai) {
    double mjd_utc = mjd_tai;
    for (int k = 0; k < 3; ++k)
        mjd_utc = mjd_tai -
                  tai_minus_utc_seconds(mjd_utc) / constants::SECONDS_PER_DAY;
    return mjd_utc;
}

double tai_to_tt(double mjd_tai) {
    return mjd_tai + TT_MINUS_TAI / constants::SECONDS_PER_DAY;
}

double tt_to_tai(double mjd_tt) {
    return mjd_tt - TT_MINUS_TAI / constants::SECONDS_PER_DAY;
}

double utc_to_tt(double mjd_utc) { return tai_to_tt(utc_to_tai(mjd_utc)); }

double tt_to_utc(double mjd_tt) { return tai_to_utc(tt_to_tai(mjd_tt)); }

double tt_to_tdb(double mjd_tt) {
    // Fairhead & Bretagnon (1990) approximation
    // TDB - TT ≈ 0.001658 sin(g) + 0.000014 sin(2g) seconds
    // where g is the mean anomaly of Earth

    double jd_tt = mjd_to_jd(mjd_tt);
    double T = julian_centuries_j2000(jd_tt);

    // Mean anomaly of Earth (radians)
    double g = constants::DEG_TO_RAD * (357.528 + 35999.050 * T);

    // TDB - TT in seconds
    double dt_seconds = 0.001658 * std::sin(g) + 0.000014 * std::sin(2.0 * g);

    return mjd_tt + dt_seconds / constants::SECONDS_PER_DAY;
}

double tdb_to_tt(double mjd_tdb) {
    // Iterative solution (Newton-Raphson)
    double mjd_tt = mjd_tdb;  // Initial guess

    for (int iter = 0; iter < 5; ++iter) {
        double mjd_tdb_calc = tt_to_tdb(mjd_tt);
        double error = mjd_tdb - mjd_tdb_calc;

        if (std::abs(error) < 1.0e-12) {
            break;
        }

        mjd_tt += error;
    }

    return mjd_tt;
}

double tai_to_gps(double mjd_tai) {
    return mjd_tai + GPS_MINUS_TAI / constants::SECONDS_PER_DAY;
}

double gps_to_tai(double mjd_gps) {
    return mjd_gps - GPS_MINUS_TAI / constants::SECONDS_PER_DAY;
}

// ============================================================================
// UT1 Conversions
// ============================================================================

// Static storage for ΔUT1 data
static std::map<double, double> dut1_table;
static bool dut1_loaded = false;
static std::string dut1_source_description = "not loaded";
/// Pole coordinates (x_p, y_p) in arcsec by MJD, from the same IERS file.
static std::map<double, std::pair<double, double>> polar_motion_table;

namespace {

/// Fallback when no IERS file is available: yearly values of UT1-UTC copied
/// from the IERS Rapid Service finals2000A.all (final values, flag "I"),
/// https://datacenter.iers.org/data/9/finals2000A.all, file of 2026-12-03.
/// The previous built-in values were up to 0.2 s off (2025-01-01: -0.150 s
/// instead of +0.0463 s). Beyond 2026-11-28 the last value is held, with a
/// warning: UT1-UTC is not predictable to better than ~0.1 s a year ahead.
void load_builtin_dut1() {
    dut1_table = {
        {58849.0, -0.1771554},  // 2020-01-01
        {59215.0, -0.1753606},  // 2021-01-01
        {59580.0, -0.1104988},  // 2022-01-01
        {59945.0, -0.0198682},  // 2023-01-01
        {60310.0, 0.0087837},   // 2024-01-01
        {60676.0, 0.0462673},   // 2025-01-01
        {61000.0, 0.0836167},   // 2025-11-21
        {61377.0, -0.0943072},  // 2026-12-03 (last final value of the file)
    };
    dut1_source_description =
        "built-in table (IERS finals2000A.all of 2026-12-03, yearly samples)";
    polar_motion_table.clear();  // the built-in table has no pole coordinates
    dut1_loaded = true;
}

/// IERS finals2000A.all fixed-width line: MJD in columns 8-15, UT1-UTC in
/// columns 59-68 (empty beyond the predictions). Returns false otherwise.
bool parse_finals_line(const std::string& line, double& mjd, double& dut1) {
    if (line.length() < 68) return false;
    const std::string mjd_str = line.substr(7, 8);
    const std::string dut1_str = line.substr(58, 10);
    if (dut1_str.find_first_not_of(' ') == std::string::npos) return false;
    try {
        mjd = std::stod(mjd_str);
        dut1 = std::stod(dut1_str);
    } catch (...) {
        return false;
    }
    return mjd > 30000.0;  // MJD of 1941: anything smaller is not a date column
}

/// IERS finals2000A.all: Bulletin A pole coordinates x_p in columns 19-27 and
/// y_p in columns 38-46, arcsec (observed "I" or predicted "P").
bool parse_finals_polar_line(const std::string& line, double& mjd,
                             double& x_arcsec, double& y_arcsec) {
    if (line.length() < 46) return false;
    const std::string x_str = line.substr(18, 9), y_str = line.substr(37, 9);
    if (x_str.find_first_not_of(' ') == std::string::npos ||
        y_str.find_first_not_of(' ') == std::string::npos)
        return false;
    try {
        mjd = std::stod(line.substr(7, 8));
        x_arcsec = std::stod(x_str);
        y_arcsec = std::stod(y_str);
    } catch (...) {
        return false;
    }
    return mjd > 30000.0;
}

/// Two-column "MJD UT1-UTC" files (comment lines start with '#').
bool parse_simple_line(const std::string& line, double& mjd, double& dut1) {
    std::istringstream iss(line);
    return static_cast<bool>(iss >> mjd >> dut1) && mjd > 30000.0 &&
           std::abs(dut1) < 1.0;
}

std::string default_eop_file() {
    if (const char* path = std::getenv("ASTDYN_EOP_FILE")) return path;
    if (const char* home = std::getenv("HOME"))
        return std::string(home) + "/.ioccultcalc/iers/finals2000A.all";
    return {};
}

void warn_once(bool& is_warned, const std::string& message) {
    if (is_warned) return;
    is_warned = true;
    std::cerr << "[time] " << message << std::endl;
}

}  // namespace

bool load_dut1_data(const std::string& filepath) {
    if (filepath.empty()) {
        load_builtin_dut1();
        return true;
    }
    std::ifstream file(filepath);
    if (!file.is_open()) return false;

    std::map<double, double> table;
    std::map<double, std::pair<double, double>> polar_table;
    std::string line;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        double mjd = 0.0, dut1 = 0.0, x_arcsec = 0.0, y_arcsec = 0.0;
        if (parse_finals_line(line, mjd, dut1) ||
            (line.length() < 40 && parse_simple_line(line, mjd, dut1))) {
            table[mjd] = dut1;
        }
        if (parse_finals_polar_line(line, mjd, x_arcsec, y_arcsec))
            polar_table[mjd] = {x_arcsec, y_arcsec};
    }
    if (table.empty()) return false;
    dut1_table = std::move(table);
    polar_motion_table = std::move(polar_table);
    dut1_source_description =
        filepath + " (MJD " +
        std::to_string(static_cast<long>(dut1_table.begin()->first)) + "-" +
        std::to_string(static_cast<long>(dut1_table.rbegin()->first)) + ")";
    dut1_loaded = true;
    return true;
}

std::string dut1_source() {
    if (!dut1_loaded) get_dut1(60676.0);
    return dut1_source_description;
}

double get_dut1(double mjd_utc) {
    static bool is_fallback_warned = false;
    static bool is_range_warned = false;
    if (!dut1_loaded) {
        const std::string eop = default_eop_file();
        if (eop.empty() || !load_dut1_data(eop)) {
            load_builtin_dut1();
            warn_once(is_fallback_warned, "UT1-UTC: no IERS file (" + eop +
                                              "); using the " +
                                              dut1_source_description);
        }
    }

    auto upper = dut1_table.lower_bound(mjd_utc);
    if (upper == dut1_table.end() ||
        (upper == dut1_table.begin() && upper->first > mjd_utc)) {
        warn_once(is_range_warned, "UT1-UTC: MJD " + std::to_string(mjd_utc) +
                                       " outside " + dut1_source_description +
                                       "; holding the nearest value");
        return upper == dut1_table.end() ? dut1_table.rbegin()->second
                                         : upper->second;
    }
    if (upper->first == mjd_utc || upper == dut1_table.begin())
        return upper->second;

    auto lower = std::prev(upper);
    const double fraction =
        (mjd_utc - lower->first) / (upper->first - lower->first);
    return lower->second + fraction * (upper->second - lower->second);
}

PolarMotion get_polar_motion(double mjd_utc) {
    static bool is_missing_warned = false;
    static bool is_range_warned = false;
    if (!dut1_loaded) get_dut1(mjd_utc);
    if (polar_motion_table.empty()) {
        warn_once(is_missing_warned,
                  "polar motion: no IERS pole coordinates (" +
                      dut1_source_description +
                      "); x_p = y_p = 0, error up to ~0.5 arcsec (~15 m on the "
                      "ground)");
        return {0.0, 0.0, false};
    }
    auto upper = polar_motion_table.lower_bound(mjd_utc);
    if (upper == polar_motion_table.end() ||
        (upper == polar_motion_table.begin() && upper->first > mjd_utc)) {
        warn_once(is_range_warned,
                  "polar motion: MJD " + std::to_string(mjd_utc) +
                      " outside the IERS table; holding the nearest value");
        const auto& nearest = upper == polar_motion_table.end()
                                  ? polar_motion_table.rbegin()->second
                                  : upper->second;
        return {nearest.first, nearest.second, true};
    }
    if (upper->first == mjd_utc || upper == polar_motion_table.begin())
        return {upper->second.first, upper->second.second, true};
    const auto lower = std::prev(upper);
    const double fraction =
        (mjd_utc - lower->first) / (upper->first - lower->first);
    return {lower->second.first +
                fraction * (upper->second.first - lower->second.first),
            lower->second.second +
                fraction * (upper->second.second - lower->second.second),
            true};
}

double utc_to_ut1(double mjd_utc) {
    double dut1 = get_dut1(mjd_utc);
    return mjd_utc + dut1 / constants::SECONDS_PER_DAY;
}

double ut1_to_utc(double mjd_ut1) {
    double dut1 = get_dut1(mjd_ut1);
    return mjd_ut1 - dut1 / constants::SECONDS_PER_DAY;
}

// ============================================================================
// Time Utilities
// ============================================================================

std::optional<double> parse_time_string(const std::string& time_string,
                                        TimeScale time_scale) {
    // Simple parser for ISO 8601 format: YYYY-MM-DD or YYYY-MM-DDTHH:MM:SS
    std::istringstream iss(time_string);
    int year, month, day, hour = 0, minute = 0;
    double second = 0.0;
    char sep;

    iss >> year >> sep >> month >> sep >> day;

    if (iss.fail()) {
        return std::nullopt;
    }

    // Try to parse time part
    if (iss >> sep >> hour >> sep >> minute >> sep >> second) {
        // Successfully parsed time
    }

    double fraction = (hour + minute / 60.0 + second / 3600.0) / 24.0;
    double mjd = calendar_to_mjd(year, month, day, fraction);

    // Convert to requested time scale
    switch (time_scale) {
        case TimeScale::UTC:
            return mjd;
        case TimeScale::TT:
            return utc_to_tt(mjd);
        case TimeScale::TDB:
            return utc_to_tdb(mjd);
        default:
            return mjd;
    }
}

std::string format_time(double mjd, TimeScale time_scale,
                        const std::string& format) {
    auto [year, month, day, fraction] = mjd_to_calendar(mjd);

    double hours_frac = fraction * 24.0;
    int hours = static_cast<int>(hours_frac);
    double minutes_frac = (hours_frac - hours) * 60.0;
    int minutes = static_cast<int>(minutes_frac);
    double seconds = (minutes_frac - minutes) * 60.0;

    std::ostringstream oss;
    oss << std::setfill('0') << std::setw(4) << year << "-" << std::setw(2)
        << month << "-" << std::setw(2) << day << " " << std::setw(2) << hours
        << ":" << std::setw(2) << minutes << ":" << std::fixed
        << std::setprecision(3) << std::setw(6) << seconds;

    return oss.str();
}

double now(TimeScale time_scale) {
    // Get current system time
    auto now = std::chrono::system_clock::now();
    auto duration = now.time_since_epoch();
    auto seconds =
        std::chrono::duration_cast<std::chrono::seconds>(duration).count();

    // Convert Unix time to MJD
    // Unix epoch (1970-01-01 00:00:00) = MJD 40587.0
    double mjd_utc = 40587.0 + seconds / constants::SECONDS_PER_DAY;

    // Convert to requested time scale
    switch (time_scale) {
        case TimeScale::UTC:
            return mjd_utc;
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

// ============================================================================
// Leap Second Management
// ============================================================================

bool load_leap_seconds(const std::string& filepath) {
    // Initialize with complete leap second history
    // Source: IERS Bulletin C and NIST
    leap_second_table.clear();

    // Complete leap second table from 1972 to 2017
    // Format: MJD of leap second introduction, TAI-UTC [seconds]
    leap_second_table[41317.0] = 10;  // 1972-01-01
    leap_second_table[41499.0] = 11;  // 1972-07-01
    leap_second_table[41683.0] = 12;  // 1973-01-01
    leap_second_table[42048.0] = 13;  // 1974-01-01
    leap_second_table[42413.0] = 14;  // 1975-01-01
    leap_second_table[42778.0] = 15;  // 1976-01-01
    leap_second_table[43144.0] = 16;  // 1977-01-01
    leap_second_table[43509.0] = 17;  // 1978-01-01
    leap_second_table[43874.0] = 18;  // 1979-01-01
    leap_second_table[44239.0] = 19;  // 1980-01-01
    leap_second_table[44786.0] = 20;  // 1981-07-01
    leap_second_table[45151.0] = 21;  // 1982-07-01
    leap_second_table[45516.0] = 22;  // 1983-07-01
    leap_second_table[46247.0] = 23;  // 1985-07-01
    leap_second_table[47161.0] = 24;  // 1988-01-01
    leap_second_table[47892.0] = 25;  // 1990-01-01
    leap_second_table[48257.0] = 26;  // 1991-01-01
    leap_second_table[48804.0] = 27;  // 1992-07-01
    leap_second_table[49169.0] = 28;  // 1993-07-01
    leap_second_table[49534.0] = 29;  // 1994-07-01
    leap_second_table[50083.0] = 30;  // 1996-01-01
    leap_second_table[50630.0] = 31;  // 1997-07-01
    leap_second_table[51179.0] = 32;  // 1999-01-01
    leap_second_table[53736.0] = 33;  // 2006-01-01
    leap_second_table[54832.0] = 34;  // 2009-01-01
    leap_second_table[56109.0] = 35;  // 2012-07-01
    leap_second_table[57204.0] = 36;  // 2015-07-01
    leap_second_table[57754.0] = 37;  // 2017-01-01

    // If filepath provided, try to load additional leap seconds from file
    // This allows updating beyond 2017 without recompiling
    if (!filepath.empty()) {
        std::ifstream file(filepath);
        if (file.is_open()) {
            std::string line;
            while (std::getline(file, line)) {
                // Expected format: YYYY-MM-DD TAI-UTC
                // Or MJD TAI-UTC
                std::istringstream iss(line);
                double mjd;
                int tai_utc;

                // Try reading as "MJD TAI-UTC"
                if (iss >> mjd >> tai_utc) {
                    leap_second_table[mjd] = tai_utc;
                }
            }
            file.close();
        }
    }

    leap_seconds_loaded = true;
    return true;
}

int get_leap_seconds(double mjd_utc) {
    // The table is built in: before, an unloaded table answered 37 s for every
    // date, and every UTC instant before 2017 was turned into the wrong TT --
    // 1-2 s for Gaia's 2014-2016 transits, 30-40 s for 1950s plates.
    if (!leap_seconds_loaded) load_leap_seconds("");

    // Find the leap second count for this date
    int leap_seconds = 10;  // Minimum value

    for (const auto& entry : leap_second_table) {
        if (mjd_utc >= entry.first) {
            leap_seconds = entry.second;
        } else {
            break;
        }
    }

    return leap_seconds;
}

}  // namespace time
}  // namespace astdyn
