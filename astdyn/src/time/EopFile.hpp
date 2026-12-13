#pragma once
/// IERS Earth orientation files: reading and table look-up.

#include <iterator>
#include <istream>
#include <map>
#include <string>
#include <utility>

namespace astdyn::time::eop {

/// Pole coordinates x_p, y_p [arcsec].
using PolePosition = std::pair<double, double>;

/// UT1-UTC [s] and pole coordinates by MJD.
struct EopTables {
    std::map<double, double> dut1;
    std::map<double, PolePosition> pole;
};

/// Tables of an IERS finals2000A.all file or of "MJD UT1-UTC" lines.
EopTables read_eop_tables(std::istream& file);

/// $ASTDYN_EOP_FILE, else ~/.ioccultcalc/iers/finals2000A.all, where ~ is
/// HOME or, when HOME is unset (Windows), USERPROFILE.
std::string default_eop_file();

/// Value of a table at a date and whether the date is outside the table.
template <typename Value>
struct Lookup {
    Value value;
    bool is_outside;
};

inline double blend(double lower, double upper, double fraction) {
    return lower + fraction * (upper - lower);
}

inline PolePosition blend(const PolePosition& lower, const PolePosition& upper,
                          double fraction) {
    return {blend(lower.first, upper.first, fraction),
            blend(lower.second, upper.second, fraction)};
}

/// Linear interpolation; outside the table the nearest value is held.
template <typename Value>
Lookup<Value> look_up(const std::map<double, Value>& table, double mjd) {
    const auto upper = table.lower_bound(mjd);
    if (upper == table.end()) return {table.rbegin()->second, true};
    if (upper == table.begin() && upper->first > mjd)
        return {upper->second, true};
    if (upper->first == mjd || upper == table.begin())
        return {upper->second, false};
    const auto lower = std::prev(upper);
    const double fraction =
        (mjd - lower->first) / (upper->first - lower->first);
    return {blend(lower->second, upper->second, fraction), false};
}

}  // namespace astdyn::time::eop
