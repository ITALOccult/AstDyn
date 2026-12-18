/**
 * @file EarthOrientation.cpp
 * @brief UT1 - UTC and polar motion from IERS files or a built-in table.
 */

#include <astdyn/io/PathUtils.hpp>
#include <astdyn/time/TimeScale.hpp>
#include <fstream>
#include <iostream>
#include <stdexcept>

#include "EopFile.hpp"
#include "TimeScaleConstants.hpp"

namespace astdyn::time {
namespace {

eop::EopTables eop_tables;
bool is_eop_loaded = false;
bool is_eop_from_file = false;
std::string eop_source_description = "not loaded";
bool is_fallback_warned = false;
bool is_dut1_range_warned = false;
bool is_pole_missing_warned = false;
bool is_pole_range_warned = false;

/// Fallback when no IERS file is available (no pole coordinates). The
/// previous built-in values were up to 0.2 s off (2025-01-01: -0.150 s
/// instead of +0.0463 s).
void load_builtin_dut1() {
    eop_tables.dut1 = std::map<double, double>(eop::BUILTIN_DUT1.begin(),
                                               eop::BUILTIN_DUT1.end());
    eop_source_description =
        "built-in table (IERS finals2000A.all of 2026-12-03, yearly samples)";
    eop_tables.pole.clear();
    is_eop_loaded = true;
    is_eop_from_file = false;
}

void warn_once(bool& is_warned, const std::string& message) {
    if (is_warned) return;
    is_warned = true;
    std::cerr << "[time] " << message << std::endl;
}

std::string description_of(const std::string& filepath,
                           const std::map<double, double>& dut1) {
    return filepath + " (MJD " +
           std::to_string(static_cast<long>(dut1.begin()->first)) + "-" +
           std::to_string(static_cast<long>(dut1.rbegin()->first)) + ")";
}

void ensure_eop_loaded() {
    if (is_eop_loaded) return;
    const std::string eop_file = eop::default_eop_file();
    if (!load_dut1_data(eop_file)) {
        load_builtin_dut1();
        warn_once(is_fallback_warned, "UT1-UTC: no IERS file (" + eop_file +
                                          "); using the " +
                                          eop_source_description);
    }
}

}  // namespace

bool load_dut1_data(const std::string& filepath) {
    if (filepath.empty()) {
        load_builtin_dut1();
        return true;
    }
    std::ifstream file(io::expand_home(filepath));
    if (!file.is_open()) return false;
    eop::EopTables tables = eop::read_eop_tables(file);
    if (tables.dut1.empty()) return false;
    eop_tables = std::move(tables);
    eop_source_description = description_of(filepath, eop_tables.dut1);
    is_eop_loaded = true;
    is_eop_from_file = true;
    return true;
}

void require_eop_file(const std::string& filepath) {
    if (filepath.empty() && is_eop_from_file) return;
    const std::string path =
        filepath.empty() ? eop::default_eop_file() : filepath;
    if (load_dut1_data(path)) return;
    throw std::runtime_error(
        "Earth orientation file not found or unreadable: " + path +
        " (IERS finals2000A.all: set ASTDYN_EOP_FILE or the configuration key "
        "earth_orientation.file)");
}

std::string dut1_source() {
    if (!is_eop_loaded) get_dut1(eop::SOURCE_PROBE_MJD);
    return eop_source_description;
}

double get_dut1(double mjd_utc) {
    ensure_eop_loaded();
    const auto found = eop::look_up(eop_tables.dut1, mjd_utc);
    if (found.is_outside) {
        warn_once(is_dut1_range_warned,
                  "UT1-UTC: MJD " + std::to_string(mjd_utc) + " outside " +
                      eop_source_description + "; holding the nearest value");
    }
    return found.value;
}

PolarMotion get_polar_motion(double mjd_utc) {
    if (!is_eop_loaded) get_dut1(mjd_utc);
    if (eop_tables.pole.empty()) {
        warn_once(is_pole_missing_warned,
                  "polar motion: no IERS pole coordinates (" +
                      eop_source_description +
                      "); x_p = y_p = 0, error up to ~0.5 arcsec (~15 m on the "
                      "ground)");
        return {0.0, 0.0, false};
    }
    const auto found = eop::look_up(eop_tables.pole, mjd_utc);
    if (found.is_outside) {
        warn_once(is_pole_range_warned,
                  "polar motion: MJD " + std::to_string(mjd_utc) +
                      " outside the IERS table; holding the nearest value");
    }
    return {found.value.first, found.value.second, true};
}

double utc_to_ut1(double mjd_utc) {
    return mjd_utc + get_dut1(mjd_utc) / constants::SECONDS_PER_DAY;
}

double ut1_to_utc(double mjd_ut1) {
    return mjd_ut1 - get_dut1(mjd_ut1) / constants::SECONDS_PER_DAY;
}

}  // namespace astdyn::time
