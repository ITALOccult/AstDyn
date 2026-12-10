#pragma once
/// Coefficients and tables of the time scale conversions.

#include <array>
#include <cstddef>
#include <utility>

namespace astdyn::time {

/// Calendar <-> Julian Day Number, Fliegel & van Flandern (1968).
namespace fliegel {
inline constexpr int JDN_SHIFT = 68569;
inline constexpr int DAYS_PER_400_YEARS = 146097;
inline constexpr int QUARTER_DIVISOR = 4;
inline constexpr int CYCLE_ROUNDING = 3;
inline constexpr int YEAR_SCALE = 4000;
inline constexpr int SCALED_DAYS_PER_4000_YEARS = 1461001;
inline constexpr int DAYS_PER_4_YEARS = 1461;
inline constexpr int DAY_SHIFT = 31;
inline constexpr int MONTH_SCALE = 80;
inline constexpr int SCALED_MONTH_DAYS = 2447;
inline constexpr int MONTH_YEAR_DIVISOR = 11;
inline constexpr int MONTHS_PER_YEAR = 12;
inline constexpr int YEARS_PER_CENTURY = 100;
inline constexpr int CENTURY_SHIFT = 49;
inline constexpr int MARCH_SHIFT = 14;
inline constexpr int YEAR_SHIFT = 4800;
inline constexpr int MONTH_SHIFT = 3;
inline constexpr int MONTH_DAYS_NUMERATOR = 153;
inline constexpr int MONTH_DAYS_DENOMINATOR = 5;
inline constexpr int DAYS_PER_YEAR = 365;
inline constexpr int YEARS_PER_400 = 400;
inline constexpr int JDN_OFFSET = 32045;
/// Julian days start at noon.
inline constexpr double HALF_DAY = 0.5;
}  // namespace fliegel

/// Clock fields of a day.
namespace day_clock {
inline constexpr double HOURS_PER_DAY = 24.0;
inline constexpr double MINUTES_PER_HOUR = 60.0;
inline constexpr double SECONDS_PER_MINUTE = 60.0;
inline constexpr double SECONDS_PER_HOUR = 3600.0;
inline constexpr int YEAR_WIDTH = 4;
inline constexpr int SECONDS_DECIMALS = 3;
inline constexpr int SECONDS_WIDTH = 6;
/// MJD of the Unix epoch, 1970-01-01 00:00:00 UTC.
inline constexpr double UNIX_EPOCH_MJD = 40587.0;
}  // namespace day_clock

/// TDB - TT, Fairhead & Bretagnon (1990):
/// 0.001658 sin(g) + 0.000014 sin(2g) s, g = Earth's mean anomaly.
namespace tdb {
inline constexpr double MEAN_ANOMALY_DEG = 357.528;
inline constexpr double MEAN_ANOMALY_RATE_DEG = 35999.050;
inline constexpr double ANNUAL_TERM_S = 0.001658;
inline constexpr double SEMIANNUAL_TERM_S = 0.000014;
inline constexpr int MAX_INVERSE_ITERATIONS = 5;
inline constexpr double INVERSE_TOLERANCE_DAYS = 1.0e-12;
}  // namespace tdb

/// UTC before integer leap seconds.
namespace utc {
/// Integer leap seconds from here.
inline constexpr double MJD_1972 = 41317.0;
/// UTC starts, with rate offsets.
inline constexpr double MJD_1961 = 37300.0;
inline constexpr double DAYS_PER_JULIAN_YEAR = 365.25;
inline constexpr double MJD_J2000 = 51544.5;
inline constexpr double J2000_YEAR = 2000.0;
/// Fixed-point iterations of TAI -> UTC.
inline constexpr int INVERSE_ITERATIONS = 3;

/// 1961-1971 UTC: TAI-UTC = offset + (MJD - base) * rate (USNO tai-utc.dat).
struct RubberSegment {
    double start_mjd, offset_s, base_mjd, rate_s_per_day;
};
inline constexpr RubberSegment RUBBER_SEGMENTS[] = {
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
}  // namespace utc

/// TT - UT before 1961, Espenak & Meeus polynomials.
namespace delta_t {
inline constexpr double MODERN_START_YEAR = 1941.0;
inline constexpr double MODERN_ORIGIN_YEAR = 1950.0;
inline constexpr double MODERN_C0 = 29.07;
inline constexpr double MODERN_C1 = 0.407;
inline constexpr double MODERN_D2 = 233.0;
inline constexpr double MODERN_D3 = 2547.0;
inline constexpr double YEAR_1920 = 1920.0;
inline constexpr double E1920_C0 = 21.20;
inline constexpr double E1920_C1 = 0.84493;
inline constexpr double E1920_C2 = -0.0761;
inline constexpr double E1920_C3 = 0.0020936;
inline constexpr double YEAR_1900 = 1900.0;
inline constexpr double E1900_C0 = -2.79;
inline constexpr double E1900_C1 = 1.494119;
inline constexpr double E1900_C2 = -0.0598939;
inline constexpr double E1900_C3 = 0.0061966;
inline constexpr double E1900_C4 = 0.000197;
inline constexpr double YEAR_1860 = 1860.0;
inline constexpr double E1860_C0 = 7.62;
inline constexpr double E1860_C1 = 0.5737;
inline constexpr double E1860_C2 = -0.251754;
inline constexpr double E1860_C3 = 0.01680668;
inline constexpr double E1860_C4 = -0.0004473624;
inline constexpr double E1860_D5 = 233174.0;
/// ~1800-1860: older positions carry arcsecond errors anyway.
inline constexpr double BEFORE_1860_S = 13.7;
}  // namespace delta_t

/// Leap seconds, IERS Bulletin C: MJD of introduction, TAI-UTC [s].
namespace leap {
inline constexpr int MINIMUM_SECONDS = 10;
inline constexpr std::array<std::pair<double, int>, 28> TABLE = {{
    {41317.0, 10},  // 1972-01-01
    {41499.0, 11},  // 1972-07-01
    {41683.0, 12},  // 1973-01-01
    {42048.0, 13},  // 1974-01-01
    {42413.0, 14},  // 1975-01-01
    {42778.0, 15},  // 1976-01-01
    {43144.0, 16},  // 1977-01-01
    {43509.0, 17},  // 1978-01-01
    {43874.0, 18},  // 1979-01-01
    {44239.0, 19},  // 1980-01-01
    {44786.0, 20},  // 1981-07-01
    {45151.0, 21},  // 1982-07-01
    {45516.0, 22},  // 1983-07-01
    {46247.0, 23},  // 1985-07-01
    {47161.0, 24},  // 1988-01-01
    {47892.0, 25},  // 1990-01-01
    {48257.0, 26},  // 1991-01-01
    {48804.0, 27},  // 1992-07-01
    {49169.0, 28},  // 1993-07-01
    {49534.0, 29},  // 1994-07-01
    {50083.0, 30},  // 1996-01-01
    {50630.0, 31},  // 1997-07-01
    {51179.0, 32},  // 1999-01-01
    {53736.0, 33},  // 2006-01-01
    {54832.0, 34},  // 2009-01-01
    {56109.0, 35},  // 2012-07-01
    {57204.0, 36},  // 2015-07-01
    {57754.0, 37},  // 2017-01-01
}};
}  // namespace leap

/// Earth orientation: IERS files and the built-in UT1-UTC table.
namespace eop {
/// Yearly UT1-UTC [s] from IERS finals2000A.all of 2026-12-03 (final values,
/// flag "I"), https://datacenter.iers.org/data/9/finals2000A.all. Beyond
/// 2026-11-28 the last value is held, with a warning: UT1-UTC is not
/// predictable to better than ~0.1 s a year ahead.
inline constexpr std::array<std::pair<double, double>, 8> BUILTIN_DUT1 = {{
    {58849.0, -0.1771554},  // 2020-01-01
    {59215.0, -0.1753606},  // 2021-01-01
    {59580.0, -0.1104988},  // 2022-01-01
    {59945.0, -0.0198682},  // 2023-01-01
    {60310.0, 0.0087837},   // 2024-01-01
    {60676.0, 0.0462673},   // 2025-01-01
    {61000.0, 0.0836167},   // 2025-11-21
    {61377.0, -0.0943072},  // 2026-12-03 (last final value of the file)
}};
/// Date used to trigger loading when only the source is asked.
inline constexpr double SOURCE_PROBE_MJD = 60676.0;

/// finals2000A.all columns (0-based start, width): MJD 8-15, UT1-UTC 59-68,
/// Bulletin A pole x_p 19-27 and y_p 38-46 [arcsec].
inline constexpr std::size_t FINALS_DUT1_MIN_LENGTH = 68;
inline constexpr std::size_t FINALS_POLE_MIN_LENGTH = 46;
inline constexpr std::size_t MJD_START = 7;
inline constexpr std::size_t MJD_WIDTH = 8;
inline constexpr std::size_t DUT1_START = 58;
inline constexpr std::size_t DUT1_WIDTH = 10;
inline constexpr std::size_t POLE_X_START = 18;
inline constexpr std::size_t POLE_Y_START = 37;
inline constexpr std::size_t POLE_WIDTH = 9;
/// Two-column "MJD UT1-UTC" lines are shorter than this.
inline constexpr std::size_t SIMPLE_LINE_MAX_LENGTH = 40;
/// MJD of 1941: anything smaller is not a date column.
inline constexpr double MIN_DATE_MJD = 30000.0;
inline constexpr double MAX_ABS_DUT1_S = 1.0;
}  // namespace eop

}  // namespace astdyn::time
