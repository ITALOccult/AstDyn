#include "MPCFields.hpp"

#include "ObservationReaderConstants.hpp"
#include "ObservationText.hpp"
#include "PackedDesignation.hpp"
#include "astdyn/utils/StringUtils.hpp"

namespace astdyn::observations::mpc_fields {

using namespace reader;
using io::mpc80::DATE;
using io::mpc80::DECLINATION;
using io::mpc80::DESIGNATION;
using io::mpc80::OBSERVATORY;
using io::mpc80::RIGHT_ASCENSION;
using utils::trim;

namespace {

std::string field(const std::string& line, Column column) {
    return line.substr(column.start, column.width);
}

/// One-letter column as text, empty when blank.
std::string letter(char c) { return c == ' ' ? "" : std::string(1, c); }

/// Magnitude, band and catalogue (columns 66-72).
void read_photometry(const std::string& line, OpticalObservation& obs) {
    if (line.length() >= MPC_BAND_COLUMN) {
        obs.magnitude = magnitude(field(line, MPC_MAGNITUDE));
        if (line.length() >= MPC_CATALOG_COLUMN && line[MPC_BAND_COLUMN] != ' ')
            obs.mag_band = line[MPC_BAND_COLUMN];
    }
    if (line.length() > MPC_CATALOG_COLUMN) {
        obs.catalog = parseCatalogCode(line[MPC_CATALOG_COLUMN]);
        obs.catalog_letter = line[MPC_CATALOG_COLUMN];
    }
}

}  // namespace

std::string designation(const std::string& columns) {
    const std::string permanent = field(columns, MPC_PACKED_NUMBER);
    const int number = packed::minor_planet_number(permanent);
    if (number > 0) return "(" + std::to_string(number) + ")";
    const std::string comet = packed::numbered_comet(permanent);
    if (!comet.empty()) return comet;
    const std::string provisional =
        packed::provisional(trim(field(columns, MPC_PROVISIONAL)));
    if (provisional.empty()) return trim(columns);
    const std::string orbit_type = trim(permanent);
    return orbit_type.empty() ? provisional : orbit_type + "/" + provisional;
}

std::optional<double> magnitude(const std::string& mag_str) {
    std::string trimmed = trim(mag_str);
    if (trimmed.empty()) return std::nullopt;
    try {
        return std::stod(trimmed);
    } catch (...) {
        return std::nullopt;
    }
}

OpticalObservation observation(const std::string& line) {
    OpticalObservation obs;
    obs.object_designation = designation(field(line, DESIGNATION));
    if (line.length() > MPC_NOTE1_COLUMN && line[MPC_DISCOVERY_COLUMN] == '*')
        obs.is_discovery = true;
    obs.note1 = letter(line[MPC_NOTE1_COLUMN]);
    obs.note2 = letter(line[MPC_NOTE2_COLUMN]);
    obs.time = text::utc_of(text::read_calendar_day(field(line, DATE)));
    obs.ra = text::right_ascension_of(field(line, RIGHT_ASCENSION));
    obs.dec = text::declination_of(field(line, DECLINATION));
    read_photometry(line, obs);
    obs.observatory_code = trim(field(line, OBSERVATORY));
    obs.sigma_ra = astrometry::Angle::from_arcsec(MPC_DEFAULT_SIGMA_ARCSEC);
    obs.sigma_dec = astrometry::Angle::from_arcsec(MPC_DEFAULT_SIGMA_ARCSEC);
    return obs;
}

}  // namespace astdyn::observations::mpc_fields
