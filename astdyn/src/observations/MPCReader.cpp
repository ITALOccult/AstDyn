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
#include "ObserverPosition.hpp"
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

namespace {

bool has_note(const std::string& line, const std::string& notes) {
    return notes.find(line[MPC_NOTE2_COLUMN]) != std::string::npos;
}

/// First record of an observation made from a spacecraft or a temporary site.
bool needs_second_record(const std::string& line) {
    return has_note(line, MPC_SATELLITE_NOTES) ||
           has_note(line, MPC_ROVING_NOTES);
}

/// Observations read so far, and a first record awaiting the observer's
/// place.
struct MpcStream {
    std::vector<OpticalObservation> observations;
    std::optional<OpticalObservation> pending;
};

/// A first record without its second is unusable (its station code has no
/// coordinates), except a transit circle, which shares the letter T.
void drop_pending(MpcStream& stream) {
    if (stream.pending &&
        stream.pending->note2 == std::string(1, MPC_TRANSIT_NOTE))
        stream.observations.push_back(*stream.pending);
    stream.pending.reset();
}

void attach_observer(MpcStream& stream, const std::string& line) {
    if (!stream.pending) return;
    auto& observation = *stream.pending;
    observation.space_observer_gcrf =
        observer_position::in_mpc_record(line, observation.time);
    if (observation.space_observer_gcrf)
        stream.observations.push_back(observation);
    stream.pending.reset();
}

void accept_record(MpcStream& stream, const std::string& line) {
    if (has_note(line, MPC_SECOND_RECORD_NOTES)) {
        attach_observer(stream, line);
        return;
    }
    drop_pending(stream);
    if (has_note(line, MPC_IGNORED_NOTES)) return;
    const auto observation = MPCReader::parseLine(line);
    if (!observation) return;
    if (needs_second_record(line))
        stream.pending = observation;
    else
        stream.observations.push_back(*observation);
}

}  // namespace

std::vector<OpticalObservation> MPCReader::readStream(std::istream& stream) {
    MpcStream records;
    std::string line;
    while (std::getline(stream, line))
        if (line.length() >= LINE_LENGTH) accept_record(records, line);
    drop_pending(records);
    return records.observations;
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

// Lines shorter than 80 columns or with unreadable numbers give nothing, and
// so does a second record: it holds the observer's place, not a position.
std::optional<OpticalObservation> MPCReader::parseLine(
    const std::string& line) {
    if (line.length() < LINE_LENGTH) return std::nullopt;
    if (has_note(line, MPC_SECOND_RECORD_NOTES)) return std::nullopt;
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
