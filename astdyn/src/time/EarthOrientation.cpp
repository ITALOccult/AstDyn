/**
 * @file EarthOrientation.cpp
 * @brief UT1 - UTC and polar motion from IERS files or a built-in table.
 */

#include <astdyn/core/ProcessWide.hpp>
#include <astdyn/io/PathUtils.hpp>
#include <astdyn/time/TimeScale.hpp>
#include <fstream>
#include <iostream>
#include <stdexcept>

#include "EopFile.hpp"
#include "TimeScaleConstants.hpp"

namespace astdyn::time {
namespace {

/// A message to give only once per process.
struct Warning {
    bool is_given = false;
};

/// The warnings that the Earth orientation can give.
struct EopWarnings {
    Warning no_file;
    Warning outside_dut1;
    Warning no_pole;
    Warning outside_pole;
};

/// The table in use and the warnings already given about it.
struct EarthOrientation {
    eop::EopTables tables;
    bool is_loaded = false;
    bool is_from_file = false;
    std::string source = "not loaded";
    EopWarnings warnings;
};

EarthOrientation& current() { return core::process_wide<EarthOrientation>(); }

/// Fallback when no IERS file is available (no pole coordinates). The
/// previous built-in values were up to 0.2 s off (2025-01-01: -0.150 s
/// instead of +0.0463 s).
void load_builtin_dut1() {
    auto& state = current();
    state.tables.dut1 = std::map<double, double>(eop::BUILTIN_DUT1.begin(),
                                                 eop::BUILTIN_DUT1.end());
    state.source =
        "built-in table (IERS finals2000A.all of 2026-12-03, yearly samples)";
    state.tables.pole.clear();
    state.is_loaded = true;
    state.is_from_file = false;
}

void warn_once(Warning& warning, const std::string& message) {
    if (warning.is_given) return;
    warning.is_given = true;
    std::cerr << "[time] " << message << std::endl;
}

std::string description_of(const std::string& filepath,
                           const std::map<double, double>& dut1) {
    return filepath + " (MJD " +
           std::to_string(static_cast<long>(dut1.begin()->first)) + "-" +
           std::to_string(static_cast<long>(dut1.rbegin()->first)) + ")";
}

void ensure_eop_loaded() {
    if (current().is_loaded) return;
    const std::string eop_file = eop::default_eop_file();
    if (!load_dut1_data(eop_file)) {
        load_builtin_dut1();
        warn_once(current().warnings.no_file, "UT1-UTC: no IERS file (" +
                                                  eop_file + "); using the " +
                                                  current().source);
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
    auto& state = current();
    state.source = description_of(filepath, tables.dut1);
    state.tables = std::move(tables);
    state.is_loaded = true;
    state.is_from_file = true;
    return true;
}

void require_eop_file(const std::string& filepath) {
    if (filepath.empty() && current().is_from_file) return;
    const std::string path =
        filepath.empty() ? eop::default_eop_file() : filepath;
    if (load_dut1_data(path)) return;
    throw std::runtime_error(
        "Earth orientation file not found or unreadable: " + path +
        " (IERS finals2000A.all: set ASTDYN_EOP_FILE or the configuration key "
        "earth_orientation.file)");
}

std::string dut1_source() {
    if (!current().is_loaded) get_dut1(eop::SOURCE_PROBE_MJD);
    return current().source;
}

double get_dut1(double mjd_utc) {
    ensure_eop_loaded();
    const auto found = eop::look_up(current().tables.dut1, mjd_utc);
    if (found.is_outside) {
        warn_once(current().warnings.outside_dut1,
                  "UT1-UTC: MJD " + std::to_string(mjd_utc) + " outside " +
                      current().source + "; holding the nearest value");
    }
    return found.value;
}

PolarMotion get_polar_motion(double mjd_utc) {
    if (!current().is_loaded) get_dut1(mjd_utc);
    if (current().tables.pole.empty()) {
        warn_once(current().warnings.no_pole,
                  "polar motion: no IERS pole coordinates (" +
                      current().source +
                      "); x_p = y_p = 0, error up to ~0.5 arcsec (~15 m on the "
                      "ground)");
        return {0.0, 0.0, false};
    }
    const auto found = eop::look_up(current().tables.pole, mjd_utc);
    if (found.is_outside) {
        warn_once(current().warnings.outside_pole,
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
