/**
 * @file MPCReader.cpp
 * @brief Implementation of MPC observation parser
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 */

#include "astdyn/observations/MPCReader.hpp"
#include "astdyn/time/TimeScale.hpp"
#include "astdyn/utils/StringUtils.hpp"
#include "MPCFields.hpp"
#include "ObservationReaderConstants.hpp"
#include "ObservationText.hpp"
#include <sstream>
#include <iomanip>
#include <cmath>
#include <algorithm>

namespace astdyn {
namespace observations {

using namespace astdyn::utils;
using namespace astdyn::observations::reader;
using io::mpc80::DESIGNATION;
using io::mpc80::LINE_LENGTH;
using io::mpc80::OBSERVATORY;

std::vector<OpticalObservation> MPCReader::readStream(std::istream& stream) {
    std::vector<OpticalObservation> result;
    std::string line;
    while (std::getline(stream, line)) {
        if (line.length() >= LINE_LENGTH) {
            auto obs = parseLine(line);
            if (obs) result.push_back(*obs);
        }
    }
    return result;
}

std::vector<OpticalObservation> MPCReader::parseString(
    const std::string& content) {
    std::istringstream iss(content);
    return readStream(iss);
}

std::vector<OpticalObservation> MPCReader::readFile(
    const std::string& filepath) {
    return text::read_file<MPCReader>(filepath);
}

// Lines shorter than 80 columns or with unreadable numbers give nothing.
std::optional<OpticalObservation> MPCReader::parseLine(
    const std::string& line) {
    if (line.length() < LINE_LENGTH) return std::nullopt;
    try {
        return mpc_fields::observation(line);
    } catch (const std::exception& e) {
        return std::nullopt;
    }
}

std::map<std::string, ObservationSet> MPCReader::readFileGrouped(
    const std::string& filepath) {
    return text::group_by_object(readFile(filepath));
}

// ============================================================================
// MPCWriter Implementation
// ============================================================================

namespace {

std::string first_char_or_blank(const std::string& note) {
    return note.empty() ? " " : note.substr(0, 1);
}

/// Columns 66-71: magnitude and band.
void write_photometry(std::ostream& ss, const OpticalObservation& obs) {
    if (obs.magnitude) {
        ss << std::right << std::fixed
           << std::setprecision(MPC_MAGNITUDE_DIGITS)
           << std::setw(MPC_MAGNITUDE.width) << *obs.magnitude;
    } else {
        ss << MPC_NO_MAGNITUDE;
    }
    ss << (obs.mag_band ? *obs.mag_band : ' ');
}

}  // namespace

void MPCWriter::writeFile(const std::string& filepath,
                          const std::vector<OpticalObservation>& observations) {
    std::ofstream file(filepath);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file for writing: " + filepath);
    }

    for (const auto& obs : observations) {
        file << formatLine(obs) << "\n";
    }
}

// Designation, discovery and notes, date, RA, Dec, photometry, station; the
// catalogue and offset columns stay blank.
std::string MPCWriter::formatLine(const OpticalObservation& obs) {
    std::stringstream ss;
    ss << std::left << std::setw(DESIGNATION.width)
       << packDesignation(obs.object_designation);
    ss << (obs.is_discovery ? "*" : " ");
    ss << first_char_or_blank(obs.note1) << first_char_or_blank(obs.note2);
    ss << formatDate(obs.time) << formatRA(obs.ra) << formatDec(obs.dec);
    ss << MPC_BLANK_57_65;
    write_photometry(ss, obs);
    ss << MPC_BLANK_72_77;
    ss << std::right << std::setw(OBSERVATORY.width) << obs.observatory_code;
    return ss.str();
}

std::string MPCWriter::packDesignation(const std::string& designation) {
    if (designation.length() > DESIGNATION.width)
        return designation.substr(0, DESIGNATION.width);
    return designation;
}

std::string MPCWriter::formatDate(time::EpochUTC t_utc) {
    auto [year, month, day, fraction] = time::mjd_to_calendar(t_utc.mjd());

    std::stringstream ss;
    ss << " " << std::setfill('0') << std::setw(MPC_YEAR_WIDTH) << year << " "
       << std::setw(MPC_MONTH_WIDTH) << month << " " << std::fixed
       << std::setprecision(MPC_DAY_DIGITS) << std::setw(MPC_DAY_WIDTH)
       << (day + fraction);
    return ss.str();
}

std::string MPCWriter::formatRA(astrometry::RightAscension ra) {
    return " " + ra.to_hms();
}

std::string MPCWriter::formatDec(astrometry::Declination dec) {
    return dec.to_dms();
}

}  // namespace observations
}  // namespace astdyn
