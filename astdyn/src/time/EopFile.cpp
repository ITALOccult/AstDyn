/**
 * @file EopFile.cpp
 * @brief Reading of IERS finals2000A.all and two-column UT1-UTC files.
 */

#include "EopFile.hpp"

#include <astdyn/io/PathUtils.hpp>
#include <astdyn/utils/StringUtils.hpp>
#include <cmath>
#include <cstdlib>
#include <optional>
#include <sstream>
#include <stdexcept>

#include "TimeScaleConstants.hpp"

namespace astdyn::time::eop {
namespace {

using utils::number_in;

struct Dut1Sample {
    double mjd;
    double dut1_s;
};

struct PoleSample {
    double mjd;
    PolePosition pole;
};

bool is_blank(const std::string& field) {
    return field.find_first_not_of(' ') == std::string::npos;
}

/// A date column: false also for NaN.
bool is_date(const std::optional<double>& mjd) {
    return mjd && *mjd > MIN_DATE_MJD;
}

std::optional<Dut1Sample> parse_finals_line(const std::string& line) {
    if (line.length() < FINALS_DUT1_MIN_LENGTH) return std::nullopt;
    const std::string dut1_text = line.substr(DUT1_START, DUT1_WIDTH);
    if (is_blank(dut1_text)) return std::nullopt;
    const auto mjd = number_in(line.substr(MJD_START, MJD_WIDTH));
    const auto dut1_s = mjd ? number_in(dut1_text) : std::nullopt;
    if (!dut1_s || !is_date(mjd)) return std::nullopt;
    return Dut1Sample{*mjd, *dut1_s};
}

std::optional<PoleSample> pole_sample_of(const std::string& mjd_text,
                                         const std::string& x_text,
                                         const std::string& y_text) {
    const auto mjd = number_in(mjd_text);
    const auto x_arcsec = mjd ? number_in(x_text) : std::nullopt;
    const auto y_arcsec = x_arcsec ? number_in(y_text) : std::nullopt;
    if (!y_arcsec || !is_date(mjd)) return std::nullopt;
    return PoleSample{*mjd, {*x_arcsec, *y_arcsec}};
}

std::optional<PoleSample> parse_finals_pole(const std::string& line) {
    if (line.length() < FINALS_POLE_MIN_LENGTH) return std::nullopt;
    const std::string x_text = line.substr(POLE_X_START, POLE_WIDTH);
    const std::string y_text = line.substr(POLE_Y_START, POLE_WIDTH);
    if (is_blank(x_text) || is_blank(y_text)) return std::nullopt;
    return pole_sample_of(line.substr(MJD_START, MJD_WIDTH), x_text, y_text);
}

std::optional<Dut1Sample> parse_simple_line(const std::string& line) {
    std::istringstream fields(line);
    Dut1Sample sample{0.0, 0.0};
    if (fields >> sample.mjd >> sample.dut1_s && sample.mjd > MIN_DATE_MJD &&
        std::abs(sample.dut1_s) < MAX_ABS_DUT1_S)
        return sample;
    return std::nullopt;
}

std::optional<Dut1Sample> dut1_sample_of(const std::string& line) {
    if (const auto sample = parse_finals_line(line)) return sample;
    if (line.length() < SIMPLE_LINE_MAX_LENGTH) return parse_simple_line(line);
    return std::nullopt;
}

void add_line(const std::string& line, EopTables& tables) {
    if (line.empty() || line[0] == '#') return;
    if (const auto sample = dut1_sample_of(line))
        tables.dut1[sample->mjd] = sample->dut1_s;
    if (const auto sample = parse_finals_pole(line))
        tables.pole[sample->mjd] = sample->pole;
}

}  // namespace

EopTables read_eop_tables(std::istream& file) {
    EopTables tables;
    for (std::string line; std::getline(file, line);) add_line(line, tables);
    return tables;
}

std::string default_eop_file() {
    const char* path = std::getenv("ASTDYN_EOP_FILE");
    if (path != nullptr && *path != '\0') return path;
    return io::expand_home("~/.ioccultcalc/iers/finals2000A.all");
}

}  // namespace astdyn::time::eop
