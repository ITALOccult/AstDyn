/**
 * @file RWOReader.cpp
 * @brief Implementation of OrbFit .rwo format parser
 * @author ITALOccult AstDyn Team
 * @date 2025-11-25
 */

#include "astdyn/observations/RWOReader.hpp"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <vector>

#include "ObservationReaderConstants.hpp"
#include "ObservationText.hpp"
#include "RWOFields.hpp"
#include "RWOObserverLine.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/utils/StringUtils.hpp"

namespace astdyn {
namespace observations {

using namespace reader;

namespace {

/// Diagnostica opzionale: ASTDYN_RWO_DEBUG=1 nelle variabili d'ambiente.
const bool g_debug = std::getenv("ASTDYN_RWO_DEBUG") != nullptr;

/// Optical ('O') and satellite ('S') records; radar ('R') is not read.
bool is_optical_record(const std::string& line) {
    return line[RWO_TYPE_COLUMN] == 'O' ||
           rwo_observer::is_satellite_line(line);
}

bool is_header_or_comment(const std::string& line) {
    if (line.empty() || line[0] == '#' || line[0] == '!') return true;
    return line.find(":") != std::string::npos ||
           line.find("END_OF_HEADER") != std::string::npos;
}

/// Date, place, station and weights of an optical record (FORMAT 110, 120,
/// 521: RA from column 51, Dec from column 104).
OpticalObservation optical_record(const std::string& line) {
    OpticalObservation obs;
    obs.object_designation =
        utils::trim(line.substr(RWO_DESIGNATION.start, RWO_DESIGNATION.width));
    obs.time = rwo_fields::date(line.substr(RWO_DATE.start, RWO_DATE.width));
    obs.ra = text::right_ascension_of(
        utils::trim(line.substr(RWO_RA.start, RWO_RA.width)));
    obs.dec = text::declination_of(line.substr(RWO_DEC.start, RWO_DEC.width));
    obs.observatory_code = rwo_fields::observatory(line);
    obs.catalog_letter = rwo_fields::catalog_letter(line);
    if (line[RWO_SATELLITE_FLAG_COLUMN] != ' ')
        obs.note2 = std::string(1, line[RWO_SATELLITE_FLAG_COLUMN]);
    rwo_fields::subtract_catalog_bias(line, obs);
    obs.magnitude = rwo_fields::magnitude(line);
    obs.sigma_ra = astrometry::Angle::from_arcsec(
        rwo_fields::sigma_arcsec(line, RWO_RA_RMS));
    obs.sigma_dec = astrometry::Angle::from_arcsec(
        rwo_fields::sigma_arcsec(line, RWO_DEC_RMS));
    obs.astdys_selected = rwo_fields::astrometry_selection_flag(line);
    return obs;
}

/// Observations read so far, and a satellite or roving record awaiting the
/// observer's place.
struct RwoStream {
    std::vector<OpticalObservation> observations;
    std::optional<OpticalObservation> pending;
    int line_num = 0;
    int version = 0;  ///< of the header; 0 before it
};

/// The version of a "version = N" header line, else @p current.
int version_in(const std::string& line, int current) {
    std::istringstream fields(line);
    std::string key, equals;
    int version = 0;
    if (fields >> key >> equals >> version && key == "version") return version;
    return current;
}

/// A record of version 3 with the three extra designation columns taken
/// out, so that it reads as version 2.
std::string as_version2(const std::string& line, int version) {
    const bool is_wide = version >= RWO_WIDE_DESIGNATION_VERSION &&
                         line.size() > RWO_TYPE_COLUMN + RWO_DESIGNATION_EXTRA;
    if (!is_wide ||
        line.compare(RWO_TYPE_COLUMN, RWO_DESIGNATION_EXTRA,
                     std::string(RWO_DESIGNATION_EXTRA, ' ')) != 0)
        return line;
    std::string narrowed = line;
    narrowed.erase(RWO_TYPE_COLUMN, RWO_DESIGNATION_EXTRA);
    return narrowed;
}

void attach_observer(RwoStream& stream, const std::string& line) {
    if (stream.pending) {
        auto& observation = *stream.pending;
        observation.space_observer_gcrf =
            rwo_observer::position(line, observation.time);
        if (observation.space_observer_gcrf)
            stream.observations.push_back(observation);
    }
    stream.pending.reset();
}

bool looks_like_observation(const std::string& line) {
    return line.length() > RWO_TYPE_COLUMN + 1 &&
           (line[RWO_TYPE_COLUMN] == 'O' || line[RWO_TYPE_COLUMN] == 'R');
}

/// Comments and lines too short for an optical record are skipped.
bool is_too_short_or_comment(const std::string& line) {
    return line.empty() || line[0] == '!' ||
           line.length() < RWO_MIN_RECORD_LENGTH;
}

// Only lines that look like observations ('O' or 'R') are reported.
void accept_record(RwoStream& stream, const std::string& line) {
    auto obs = RWOReader::parseLine(line);
    if (obs && rwo_observer::is_needed_by(line)) {
        stream.pending = obs;
    } else if (obs) {
        stream.observations.push_back(*obs);
    } else if (g_debug && looks_like_observation(line)) {
        std::cerr << "RWOReader: riga " << stream.line_num
                  << " non interpretabile.\n";
    }
}

}  // namespace

// An S or V line without its s or v line is unusable: any other line drops
// it.
std::vector<OpticalObservation> RWOReader::readStream(std::istream& stream) {
    RwoStream rwo;
    std::string line;
    while (std::getline(stream, line)) {
        rwo.line_num++;
        rwo.version = version_in(line, rwo.version);
        line = as_version2(line, rwo.version);
        if (is_header_or_comment(line)) continue;
        if (rwo_observer::is_observer_line(line)) {
            attach_observer(rwo, line);
            continue;
        }
        rwo.pending.reset();
        accept_record(rwo, line);
    }
    if (g_debug) {
        std::cerr << "RWOReader: " << rwo.observations.size()
                  << " osservazioni da " << rwo.line_num << " righe.\n";
    }
    return rwo.observations;
}

// RWO is OrbFit's own format, not MPC: it is read by its own columns.
std::vector<OpticalObservation> RWOReader::readFile(
    const std::string& filepath) {
    return text::read_file<RWOReader>(filepath);
}

// Official RWO observation lines have 'O' at index 11 (optical) or 'R'
// (radar); a satellite observation is an 'S' line followed by its 's' line.
std::optional<OpticalObservation> RWOReader::parseLine(
    const std::string& line) {
    if (is_too_short_or_comment(line)) return std::nullopt;
    if (!is_optical_record(line)) {
        if (g_debug && line[RWO_TYPE_COLUMN] == 'R')
            std::cerr << "RWOReader: non ottica ('O' at 11): '"
                      << line[RWO_TYPE_COLUMN] << "'\n";
        return std::nullopt;
    }
    try {
        return optical_record(line);
    } catch (const std::exception& e) {
        std::cerr << "Error parsing RWO line: " << e.what() << "\n";
        return std::nullopt;
    }
}

std::map<std::string, ObservationSet> RWOReader::readFileGrouped(
    const std::string& filepath) {
    return text::group_by_object(readFile(filepath));
}

}  // namespace observations
}  // namespace astdyn
