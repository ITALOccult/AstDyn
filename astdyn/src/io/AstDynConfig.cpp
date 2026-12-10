/**
 * @file AstDynConfig.cpp
 * @brief Implementation of AstDyn configuration parsers
 */

#include "astdyn/io/AstDynConfig.hpp"
#include "astdyn/propagation/OrbitalElements.hpp"
#include "astdyn/observations/MPCReader.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/time/TimeScale.hpp"
#include "AstDynConfigConstants.hpp"
#include <fstream>
#include <sstream>
#include <algorithm>
#include <iostream>
#include <iomanip>

namespace astdyn::config {

using namespace astdyn::constants;
using namespace astdyn::propagation;
using namespace astdyn::observations;
using namespace astdyn::config::file_layout;

namespace {

/// Line 2 of an .oef file, e.g. "KEP 60310.0 TDB ECLM J2000 MEAN"; the
/// frame is split in two words ("ECLM J2000", "EQUA J2000").
std::string read_oef_header(std::istream& file, OrbitalElementFile& oef) {
    std::string line;
    std::getline(file, line);
    std::istringstream iss(line);
    std::string ref2, type_str;
    iss >> oef.element_format >> oef.epoch_mjd >> oef.time_scale >>
        oef.reference_frame >> ref2 >> type_str;
    oef.reference_frame = oef.reference_frame + " " + ref2;
    return type_str;
}

/// Lines 3-8 of a KEP .oef file: a [AU], e, i, Omega, omega, M [deg].
KeplerianElements read_oef_keplerian(std::istream& file, double epoch_mjd) {
    KeplerianElements kep;
    file >> kep.semi_major_axis >> kep.eccentricity >> kep.inclination >>
        kep.longitude_ascending_node >> kep.argument_perihelion >>
        kep.mean_anomaly;
    kep.epoch = time::EpochTDB::from_mjd(epoch_mjd);
    kep.inclination = kep.inclination * DEG_TO_RAD;
    kep.longitude_ascending_node = kep.longitude_ascending_node * DEG_TO_RAD;
    kep.argument_perihelion = kep.argument_perihelion * DEG_TO_RAD;
    kep.mean_anomaly = kep.mean_anomaly * DEG_TO_RAD;
    kep.gravitational_parameter = GMS;
    return kep;
}

void write_oef_keplerian(std::ostream& file, const KeplerianElements& kep) {
    file << std::setprecision(OEF_SHAPE_DIGITS) << kep.semi_major_axis << "\n"
         << std::setprecision(OEF_SHAPE_DIGITS) << kep.eccentricity << "\n"
         << std::setprecision(OEF_ANGLE_DIGITS)
         << (kep.inclination * RAD_TO_DEG) << "\n"
         << std::setprecision(OEF_ANGLE_DIGITS)
         << (kep.longitude_ascending_node * RAD_TO_DEG) << "\n"
         << std::setprecision(OEF_ANGLE_DIGITS)
         << (kep.argument_perihelion * RAD_TO_DEG) << "\n"
         << std::setprecision(OEF_ANGLE_DIGITS)
         << (kep.mean_anomaly * RAD_TO_DEG) << "\n";
}

/// Observation lines: long enough and not a comment (!) or header (%, #).
bool is_rwo_data_line(const std::string& line) {
    if (line.length() < RWO_MIN_LINE_LENGTH) return false;
    return !(line[0] == '!' || line[0] == '%' || line[0] == '#');
}

std::string rwo_designation(const std::string& line) {
    std::string designation = line.substr(0, RWO_DESIGNATION_WIDTH);
    size_t end = designation.find_last_not_of(" ");
    if (end != std::string::npos) designation = designation.substr(0, end + 1);
    return designation;
}

/// "YYYY MM DD.dddddddddd" (UTC).
time::EpochUTC rwo_date(const std::string& line) {
    std::istringstream date_iss(line.substr(RWO_DATE_START, RWO_DATE_WIDTH));
    int year, month;
    double day;
    date_iss >> year >> month >> day;
    int day_int = static_cast<int>(day);
    double fraction = day - day_int;
    double mjd_val =
        astdyn::time::calendar_to_mjd(year, month, day_int, fraction);
    return time::EpochUTC::from_mjd(mjd_val);
}

/// "HH MM SS.sss".
astrometry::RightAscension rwo_right_ascension(const std::string& line) {
    std::istringstream ra_iss(line.substr(RWO_RA_START, RWO_RA_WIDTH));
    int ra_h, ra_m;
    double ra_s;
    ra_iss >> ra_h >> ra_m >> ra_s;
    double ra_deg = ra_h * DEG_PER_HOUR + ra_m * DEG_PER_TIME_MINUTE +
                    ra_s * DEG_PER_TIME_SECOND;
    return astrometry::RightAscension(astrometry::Angle::from_deg(ra_deg));
}

/// "sDD MM SS.ss".
astrometry::Declination rwo_declination(const std::string& line) {
    std::string dec_str = line.substr(RWO_DEC_START, RWO_DEC_WIDTH);
    std::istringstream dec_iss(dec_str.substr(1));
    int dec_d, dec_m;
    double dec_s;
    dec_iss >> dec_d >> dec_m >> dec_s;
    double dec_deg = dec_d + dec_m / ARCMIN_PER_DEG + dec_s / ARCSEC_PER_DEG;
    if (dec_str[0] == '-') dec_deg = -dec_deg;
    return astrometry::Declination(astrometry::Angle::from_deg(dec_deg));
}

/// Designation, discovery mark, date, RA and Dec of an AstDyS .rwo line.
OpticalObservation rwo_optical(const std::string& line) {
    if (line.length() < RWO_MIN_PARSED_LENGTH)
        throw std::runtime_error(
            "RWO line too short (need at least 114 chars for Dec)");
    OpticalObservation obs;
    obs.object_designation = rwo_designation(line);
    const char mark = line[RWO_DISCOVERY_COLUMN];
    if (line.length() > RWO_DISCOVERY_COLUMN && mark != ' ')
        obs.is_discovery = (mark == '*' || mark == 'A');
    obs.time = rwo_date(line);
    obs.ra = rwo_right_ascension(line);
    obs.dec = rwo_declination(line);
    obs.sigma_ra = astrometry::Angle::from_arcsec(RWO_DEFAULT_SIGMA_ARCSEC);
    obs.sigma_dec = astrometry::Angle::from_arcsec(RWO_DEFAULT_SIGMA_ARCSEC);
    return obs;
}

/// Weights, residuals and selection flag after the optical columns.
void read_rwo_extension(const std::string& line, RWOObservation& rwo) {
    std::istringstream iss(line.substr(RWO_EXTENDED_START));
    iss >> rwo.weight_ra >> rwo.weight_dec >> rwo.residual_ra >>
        rwo.residual_dec >> rwo.selection_flag;
    rwo.outlier = (rwo.weight_ra == 0.0 || rwo.weight_dec == 0.0);
}

}  // namespace

// ============================================================================
// OEFFileHandler Implementation
// ============================================================================

OrbitalElementFile OEFFileHandler::read(const std::string& filename) {
    OrbitalElementFile oef;
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open OEF file: " + filename);
    }
    std::string line;
    std::getline(file, line);
    oef.object_name = line;
    oef.element_type = parseElementType(read_oef_header(file, oef));
    if (oef.element_format == "KEP")
        oef.keplerian = read_oef_keplerian(file, oef.epoch_mjd);
    oef.has_covariance = false;
    return oef;
}

void OEFFileHandler::write(const std::string& filename,
                           const OrbitalElementFile& oef) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot write OEF file: " + filename);
    }
    file << oef.object_name << "\n";
    file << oef.element_format << " " << std::fixed
         << std::setprecision(OEF_EPOCH_DIGITS) << oef.epoch_mjd << " "
         << oef.time_scale << " " << oef.reference_frame << " "
         << elementTypeToString(oef.element_type) << "\n";
    if (oef.element_format == "KEP") write_oef_keplerian(file, oef.keplerian);
}

KeplerianElements OEFFileHandler::meanToOsculating(
    const KeplerianElements& mean_elements) {
    return mean_to_osculating(mean_elements, SUN_J2);
}

KeplerianElements OEFFileHandler::osculatingToMean(
    const KeplerianElements& osc_elements) {
    return osculating_to_mean(osc_elements, SUN_J2);
}

OrbitalElementSubType OEFFileHandler::parseElementType(
    const std::string& type_str) {
    if (type_str == "MEAN" || type_str == "MEA") {
        return OrbitalElementSubType::MEAN;
    } else if (type_str == "PROPER" || type_str == "PROP") {
        return OrbitalElementSubType::PROPER;
    }
    return OrbitalElementSubType::OSCULATING;
}

std::string OEFFileHandler::elementTypeToString(OrbitalElementSubType type) {
    switch (type) {
        case OrbitalElementSubType::MEAN:
            return "MEAN";
        case OrbitalElementSubType::PROPER:
            return "PROPER";
        default:
            return "OSC";
    }
}

// ============================================================================
// RWOFileHandler Implementation
// ============================================================================

// Malformed lines are skipped.
std::vector<RWOObservation> RWOFileHandler::read(const std::string& filename) {
    std::vector<RWOObservation> observations;
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open RWO file: " + filename);
    }
    std::string line;
    while (std::getline(file, line)) {
        if (!is_rwo_data_line(line)) continue;
        try {
            observations.push_back(parseLine(line));
        } catch (...) {
            continue;
        }
    }
    return observations;
}

void RWOFileHandler::write(const std::string& filename,
                           const std::vector<RWOObservation>& observations) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot write RWO file: " + filename);
    }

    for (const auto& obs : observations) {
        file << formatLine(obs) << "\n";
    }
}

// AstDyS .rwo line (MPC-like, other columns): designation 1-12, discovery
// mark 16, date 18-34, RA 51-62, Dec 104-115; weights and residuals after
// column 80 when present.
RWOObservation RWOFileHandler::parseLine(const std::string& line) {
    RWOObservation rwo;
    try {
        rwo.observation = rwo_optical(line);
    } catch (...) {
        throw std::runtime_error("Failed to parse RWO line");
    }
    if (line.length() > RWO_EXTENDED_START) read_rwo_extension(line, rwo);
    return rwo;
}

// Only the designation and the extension: the MPC columns are not written.
std::string RWOFileHandler::formatLine(const RWOObservation& obs) {
    std::ostringstream oss;
    oss << std::left << std::setw(RWO_DESIGNATION_WIDTH)
        << obs.observation.object_designation;
    oss << std::fixed << std::setprecision(RWO_EXTENSION_DIGITS) << " "
        << std::setw(RWO_WEIGHT_WIDTH) << obs.weight_ra << " "
        << std::setw(RWO_WEIGHT_WIDTH) << obs.weight_dec << " "
        << std::setw(RWO_RESIDUAL_WIDTH) << obs.residual_ra << " "
        << std::setw(RWO_RESIDUAL_WIDTH) << obs.residual_dec << " "
        << obs.selection_flag;
    return oss.str();
}

// ============================================================================
// AstDynConfigManager Implementation
// ============================================================================

bool AstDynConfigManager::loadConfiguration(const std::string& base_path,
                                            const std::string& object_name) {
    object_name_ = object_name;

    // Option parsing (.opt) removed in favor of JSON
    // Only loading elements and observations here

    // Load .oef file (required)
    std::string oef_file = base_path + "/" + object_name + ".oef";
    if (!loadOEF(oef_file)) {
        return false;
    }

    // Try .rwo first, then .obs
    std::string rwo_file = base_path + "/" + object_name + ".rwo";
    if (!loadRWO(rwo_file)) {
        std::string obs_file = base_path + "/" + object_name + ".obs";
        if (!loadOBS(obs_file)) {
            std::cerr << "Warning: No observation file found\n";
        }
    }

    return true;
}

KeplerianElements AstDynConfigManager::getOsculatingElements() const {
    if (oef_data_.element_type == OrbitalElementSubType::MEAN) {
        return OEFFileHandler::meanToOsculating(oef_data_.keplerian);
    }
    return oef_data_.keplerian;
}

KeplerianElements AstDynConfigManager::getOriginalElements() const {
    return oef_data_.keplerian;
}

std::vector<OpticalObservation> AstDynConfigManager::getValidObservations()
    const {
    std::vector<OpticalObservation> valid_obs;
    for (const auto& rwo : observations_) {
        if (rwo.weight_ra > 0.0 && rwo.weight_dec > 0.0) {
            valid_obs.push_back(rwo.observation);
        }
    }
    return valid_obs;
}

bool AstDynConfigManager::saveConfiguration(
    const std::string& base_path, const std::string& object_name) const {
    try {
        // Option saving removed

        // Save .oef
        OEFFileHandler::write(base_path + "/" + object_name + ".oef",
                              oef_data_);

        // Save .rwo
        RWOFileHandler::write(base_path + "/" + object_name + ".rwo",
                              observations_);

        return true;
    } catch (...) {
        return false;
    }
}

bool AstDynConfigManager::exportForLegacyFortran(
    const std::string& output_dir, const std::string& object_name) const {
    return saveConfiguration(output_dir, object_name);
}

bool AstDynConfigManager::loadOEF(const std::string& filename) {
    try {
        oef_data_ = OEFFileHandler::read(filename);
        return true;
    } catch (const std::exception& e) {
        std::cerr << "Failed to load OEF: " << e.what() << "\n";
        return false;
    }
}

bool AstDynConfigManager::loadRWO(const std::string& filename) {
    try {
        observations_ = RWOFileHandler::read(filename);
        return true;
    } catch (...) {
        return false;
    }
}

bool AstDynConfigManager::loadOBS(const std::string& filename) {
    try {
        // Load standard MPC observations
        auto mpc_obs = MPCReader::readFile(filename);

        // Convert to RWO format
        observations_.clear();
        for (const auto& obs : mpc_obs) {
            RWOObservation rwo;
            rwo.observation = obs;
            rwo.weight_ra = 1.0;
            rwo.weight_dec = 1.0;
            observations_.push_back(rwo);
        }
        return true;
    } catch (...) {
        return false;
    }
}

}  // namespace astdyn::config
