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
#include "astdyn/core/Constants.hpp"
#include "astdyn/utils/StringUtils.hpp"

namespace astdyn {
namespace observations {

using namespace reader;

namespace {

/// Diagnostica opzionale: ASTDYN_RWO_DEBUG=1 nelle variabili d'ambiente.
const bool g_debug = std::getenv("ASTDYN_RWO_DEBUG") != nullptr;

bool has_satellite_mark(const std::string& line, char mark) {
    return line.size() > RWO_SATELLITE_FLAG_COLUMN &&
           line[RWO_TYPE_COLUMN] == 'S' &&
           line[RWO_SATELLITE_FLAG_COLUMN] == mark;
}

bool is_satellite_line(const std::string& line) {
    return has_satellite_mark(line, 'S');
}

bool is_satellite_position_line(const std::string& line) {
    return has_satellite_mark(line, 's');
}

/// Optical ('O') and satellite ('S') records; radar ('R') is not read.
bool is_optical_record(const std::string& line) {
    return line[RWO_TYPE_COLUMN] == 'O' || is_satellite_line(line);
}

bool is_header_or_comment(const std::string& line) {
    if (line.empty() || line[0] == '#' || line[0] == '!') return true;
    return line.find(":") != std::string::npos ||
           line.find("END_OF_HEADER") != std::string::npos;
}

/// Second line of a satellite observation: geocentric equatorial position of
/// the observer, flag 1 = km, 2 = AU (MPC convention), read by COLUMN.
///
/// Splitting on blanks broke on the optional note in column 15: the TESS lines
/// of 2023 carry it ("S s 0 2023 ..."), those of 2021 do not, and every field
/// slid by one -- the date read as the unit flag, "1" as the x coordinate.
/// (316) Goberta's 836 observations of late 2023 came out 50" off.
std::optional<math::Vector3<core::GCRF, physics::Distance>>
parse_space_observer(const std::string& line) {
    if (line.size() <= RWO_SPACE_UNIT_COLUMN) return std::nullopt;
    std::istringstream in(line.substr(RWO_SPACE_UNIT_COLUMN + 1));
    double x = 0.0, y = 0.0, z = 0.0;
    if (!(in >> x >> y >> z)) return std::nullopt;
    const double unit_m = (line[RWO_SPACE_UNIT_COLUMN] == RWO_SPACE_UNIT_AU)
                              ? constants::AU * M_PER_KM
                              : M_PER_KM;
    return math::Vector3<core::GCRF, physics::Distance>::from_si(
        x * unit_m, y * unit_m, z * unit_m);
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
    rwo_fields::subtract_catalog_bias(line, obs);
    obs.magnitude = rwo_fields::magnitude(line);
    obs.sigma_ra = astrometry::Angle::from_arcsec(
        rwo_fields::sigma_arcsec(line, RWO_RA_RMS));
    obs.sigma_dec = astrometry::Angle::from_arcsec(
        rwo_fields::sigma_arcsec(line, RWO_DEC_RMS));
    obs.astdys_selected = rwo_fields::astrometry_selection_flag(line);
    return obs;
}

/// Observations read so far, and a satellite record awaiting its position.
struct RwoStream {
    std::vector<OpticalObservation> observations;
    std::optional<OpticalObservation> pending_satellite;
    int line_num = 0;
};

void attach_satellite_position(RwoStream& stream, const std::string& line) {
    if (stream.pending_satellite) {
        stream.pending_satellite->space_observer_gcrf =
            parse_space_observer(line);
        if (stream.pending_satellite->space_observer_gcrf)
            stream.observations.push_back(*stream.pending_satellite);
    }
    stream.pending_satellite.reset();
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
    if (obs && is_satellite_line(line)) {
        stream.pending_satellite = obs;
    } else if (obs) {
        stream.observations.push_back(*obs);
    } else if (g_debug && looks_like_observation(line)) {
        std::cerr << "RWOReader: riga " << stream.line_num
                  << " non interpretabile.\n";
    }
}

}  // namespace

// An S line without its s line is unusable: any other line drops it.
std::vector<OpticalObservation> RWOReader::readStream(std::istream& stream) {
    RwoStream rwo;
    std::string line;
    while (std::getline(stream, line)) {
        rwo.line_num++;
        if (is_header_or_comment(line)) continue;
        if (is_satellite_position_line(line)) {
            attach_satellite_position(rwo, line);
            continue;
        }
        rwo.pending_satellite.reset();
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
