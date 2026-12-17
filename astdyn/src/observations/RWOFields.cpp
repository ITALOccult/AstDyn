#include "RWOFields.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <vector>

#include "ObservationReaderConstants.hpp"
#include "ObservationText.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/utils/StringUtils.hpp"

namespace astdyn::observations::rwo_fields {

using namespace reader;
using utils::trim;

namespace {

bool is_plausible(const text::CalendarDay& d) {
    return !(d.year < MIN_PLAUSIBLE_YEAR || d.year > MAX_PLAUSIBLE_YEAR ||
             d.month < 1 || d.month > MONTHS_PER_YEAR || d.day < 1 ||
             d.day > MAX_DAY_OF_MONTH);
}

bool is_code_at(const std::string& line, size_t i) {
    return std::isalnum(line[i]) && std::isalnum(line[i + 1]) &&
           std::isalnum(line[i + 2]);
}

// Truncated lines: the first three alphanumerics in the 20 columns before
// the last non-blank one.
std::string scanned_observatory(const std::string& line) {
    size_t pos = line.length() - 1;
    while (pos > RWO_SCAN_STOP_COLUMN && std::isspace(line[pos])) pos--;
    if (pos < RWO_SCAN_MIN_COLUMN) return GEOCENTRE_CODE;
    for (size_t i = pos - RWO_SCAN_BACK; i < pos - 2; i++)
        if (is_code_at(line, i)) return line.substr(i, RWO_OBSERVATORY.width);
    return GEOCENTRE_CODE;
}

std::optional<double> token_at(const std::string& fields, size_t index) {
    std::istringstream in(fields);
    std::string token;
    for (size_t i = 0; i <= index; ++i) {
        if (!(in >> token)) return std::nullopt;
    }
    try {
        return std::stod(token);
    } catch (...) {
        return std::nullopt;
    }
}

// Digits and dots only: an unreadable value is no magnitude.
std::optional<double> plausible_magnitude(const std::string& digits) {
    try {
        const double mag = std::stod(digits);
        if (mag >= 0.0 && mag < RWO_MAX_MAGNITUDE) return mag;
        return std::nullopt;
    } catch (...) {
        return std::nullopt;
    }
}

}  // namespace

time::EpochUTC date(const std::string& date_str) {
    const text::CalendarDay d = text::read_calendar_day(date_str);
    if (!is_plausible(d)) {
        std::cerr << "WARNING: Invalid date parsed: " << d.year << "/"
                  << d.month << "/" << d.day << " from string: '" << date_str
                  << "'" << "\n";
    }
    return text::utc_of(d);
}

// 999 is AstDyS's weight ~0, not "use the default": only values at or
// below RWO_MIN_RMS_ARCSEC fall back.
double sigma_arcsec(const std::string& line, Column column) {
    if (line.length() < column.start + column.width)
        return RWO_DEFAULT_SIGMA_ARCSEC;
    try {
        std::string rms_str = line.substr(column.start, column.width);
        size_t first = rms_str.find_first_not_of(" ");
        if (first == std::string::npos) return RWO_DEFAULT_SIGMA_ARCSEC;
        size_t last = rms_str.find_last_not_of(" ");
        double val = std::stod(rms_str.substr(first, (last - first + 1)));
        return (val > RWO_MIN_RMS_ARCSEC) ? val : RWO_DEFAULT_SIGMA_ARCSEC;
    } catch (...) {
        return RWO_DEFAULT_SIGMA_ARCSEC;
    }
}

std::string observatory(const std::string& line) {
    if (line.size() >= RWO_OBSERVATORY.start + RWO_OBSERVATORY.width) {
        const std::string code =
            line.substr(RWO_OBSERVATORY.start, RWO_OBSERVATORY.width);
        if (std::all_of(code.begin(), code.end(),
                        [](unsigned char c) { return std::isalnum(c); }))
            return code;
    }
    return scanned_observatory(line);
}

// Campo "Val" a colonna 156 (0-based), 4 caratteri: "18.1", "19.13"
// troncato dal formato stesso. La ricerca a tappeto partiva da colonna 110
// e trovava i secondi di declinazione, restituendo 26.5 come magnitudine.
std::optional<double> magnitude(const std::string& line) {
    if (line.length() <= RWO_MAGNITUDE.start) return std::nullopt;
    std::string mag_str =
        trim(line.substr(RWO_MAGNITUDE.start, RWO_MAGNITUDE.width));
    mag_str.erase(std::remove_if(mag_str.begin(), mag_str.end(),
                                 [](unsigned char c) {
                                     return !std::isdigit(c) && c != '.';
                                 }),
                  mag_str.end());
    if (mag_str.empty()) return std::nullopt;
    return plausible_magnitude(mag_str);
}

std::optional<bool> astrometry_selection_flag(const std::string& line) {
    std::istringstream tokens(line);
    std::vector<std::string> fields;
    for (std::string field; tokens >> field;) fields.push_back(field);
    if (fields.size() < RWO_MIN_FLAG_FIELDS) return std::nullopt;
    const std::string& flag = fields[fields.size() - 2];
    if (flag == "1") return true;
    if (flag == "0") return false;
    return std::nullopt;
}

char catalog_letter(const std::string& line) {
    return line.size() > RWO_CATALOG_COLUMN ? line[RWO_CATALOG_COLUMN] : ' ';
}

/// The FCCT14 catalogue debiasing that AstDyS publishes in the "Bias" columns,
/// in arcsec of great circle. It is subtracted from the observation: AstDyS
/// residuals equal (observed - bias) - computed, which on the 4641 accepted
/// observations of (3830) brought ours from 0.10" to 0.05" of the theirs.
void subtract_catalog_bias(const std::string& line, OpticalObservation& obs) {
    if (line.size() < RWO_DEC_FIELDS + RWO_FIELDS_WIDTH) return;
    const auto bias_ra_arcsec =
        token_at(line.substr(RWO_RA_FIELDS, RWO_FIELDS_WIDTH), RWO_BIAS_TOKEN);
    const auto bias_dec_arcsec =
        token_at(line.substr(RWO_DEC_FIELDS, RWO_FIELDS_WIDTH), RWO_BIAS_TOKEN);
    if (!bias_ra_arcsec || !bias_dec_arcsec) return;
    const double cos_dec =
        std::max(std::cos(obs.dec.to_rad()), RWO_MIN_COS_DEC);
    const double arcsec_to_rad = constants::ARCSEC_TO_RAD;
    obs.catalog_bias_ra_arcsec = *bias_ra_arcsec;
    obs.catalog_bias_dec_arcsec = *bias_dec_arcsec;
    obs.ra = astrometry::RightAscension::from_rad(
        obs.ra.to_rad() - *bias_ra_arcsec * arcsec_to_rad / cos_dec);
    obs.dec = astrometry::Declination::from_rad(
        obs.dec.to_rad() - *bias_dec_arcsec * arcsec_to_rad);
}

}  // namespace astdyn::observations::rwo_fields
