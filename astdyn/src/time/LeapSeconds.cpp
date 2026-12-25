/**
 * @file LeapSeconds.cpp
 * @brief Table of TAI - UTC leap seconds from 1972.
 */

#include <astdyn/core/ProcessWide.hpp>
#include <astdyn/time/TimeScale.hpp>
#include <fstream>
#include <map>
#include <sstream>

#include "TimeScaleConstants.hpp"

namespace astdyn::time {
namespace {

/// TAI - UTC [s] from each MJD on.
struct LeapSeconds {
    std::map<double, int> table;
    bool is_loaded = false;
};

LeapSeconds& current() { return core::process_wide<LeapSeconds>(); }

/// Adds the "MJD TAI-UTC" lines of a file; other lines are skipped.
void add_leap_seconds_from(const std::string& filepath) {
    std::ifstream file(filepath);
    std::string line;
    while (std::getline(file, line)) {
        std::istringstream fields(line);
        double mjd;
        int tai_minus_utc;
        if (fields >> mjd >> tai_minus_utc) {
            current().table[mjd] = tai_minus_utc;
        }
    }
}

}  // namespace

bool load_leap_seconds(const std::string& filepath) {
    current().table =
        std::map<double, int>(leap::TABLE.begin(), leap::TABLE.end());
    // A file can add leap seconds after 2017 without recompiling.
    if (!filepath.empty()) add_leap_seconds_from(filepath);
    current().is_loaded = true;
    return true;
}

int get_leap_seconds(double mjd_utc) {
    // The table is built in: before, an unloaded table answered 37 s for every
    // date, and every UTC instant before 2017 was turned into the wrong TT --
    // 1-2 s for Gaia's 2014-2016 transits, 30-40 s for 1950s plates.
    if (!current().is_loaded) load_leap_seconds("");
    int leap_seconds = leap::MINIMUM_SECONDS;
    for (const auto& [start_mjd, seconds] : current().table) {
        if (mjd_utc < start_mjd) break;
        leap_seconds = seconds;
    }
    return leap_seconds;
}

}  // namespace astdyn::time
