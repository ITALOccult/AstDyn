#include "MPCFields.hpp"

#include "ObservationReaderConstants.hpp"
#include "ObservationText.hpp"
#include "astdyn/utils/StringUtils.hpp"

namespace astdyn::observations::mpc_fields {

using namespace reader;
using io::mpc80::DATE;
using io::mpc80::DECLINATION;
using io::mpc80::DESIGNATION;
using io::mpc80::OBSERVATORY;
using io::mpc80::PACKED_CENTURIES;
using io::mpc80::PACKED_YEAR;
using io::mpc80::RIGHT_ASCENSION;
using utils::trim;

namespace {

/// Note 1 codes of the MPC format and their meaning.
struct NoteName {
    char code;
    const char* name;
};

const NoteName NOTE1_NAMES[] = {{'*', "Discovery"},
                                {'P', "Photographic"},
                                {'e', "Encoder"},
                                {'C', "CCD"},
                                {'T', "Meridian/Transit Circle"},
                                {'M', "Micrometer"},
                                {'V', "Roving Observer"}};

std::string field(const std::string& line, Column column) {
    return line.substr(column.start, column.width);
}

bool is_between(char c, char first, char last) {
    return c >= first && c <= last;
}

int number_or_zero(const std::string& digits, int base) {
    try {
        return base + std::stoi(digits);
    } catch (...) {
        return 0;
    }
}

/// Magnitude, band and catalogue (columns 66-72).
void read_photometry(const std::string& line, OpticalObservation& obs) {
    if (line.length() >= MPC_BAND_COLUMN) {
        obs.magnitude = magnitude(field(line, MPC_MAGNITUDE));
        if (line.length() >= MPC_CATALOG_COLUMN && line[MPC_BAND_COLUMN] != ' ')
            obs.mag_band = line[MPC_BAND_COLUMN];
    }
    if (line.length() > MPC_CATALOG_COLUMN)
        obs.catalog = parseCatalogCode(line[MPC_CATALOG_COLUMN]);
}

}  // namespace

std::string designation(const std::string& packed) {
    std::string num_part = field(packed, MPC_PACKED_NUMBER);
    if (num_part[0] != ' ') {
        int number = unpack_number(num_part);
        if (number > 0) return "(" + std::to_string(number) + ")";
    }
    if (!trim(field(packed, MPC_PROVISIONAL)).empty())
        return unpack_provisional(packed);
    return trim(packed);
}

std::string note1(char c) {
    for (const auto& note : NOTE1_NAMES)
        if (note.code == c) return note.name;
    return "";
}

std::string note2(char c) {
    if (is_between(c, '0', '9')) return std::string(1, c);
    if (is_between(c, 'A', 'Z')) return std::string(1, c);
    return "";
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

int unpack_number(const std::string& packed) {
    if (packed.empty()) return 0;
    const char first = packed[0];
    if (is_between(first, '0', '9')) return number_or_zero(packed, 0);
    const std::string digits =
        packed.substr(PACKED_NUMBER_DIGITS.start, PACKED_NUMBER_DIGITS.width);
    if (is_between(first, 'A', 'Z'))
        return number_or_zero(digits, FIRST_UPPER_LETTER_NUMBER +
                                          (first - 'A') * NUMBERS_PER_LETTER);
    if (is_between(first, 'a', 'z'))
        return number_or_zero(digits, FIRST_LOWER_LETTER_NUMBER +
                                          (first - 'a') * NUMBERS_PER_LETTER);
    return 0;
}

std::string unpack_provisional(const std::string& packed) {
    std::string trimmed = trim(packed);
    if (trimmed.length() < PACKED_PROVISIONAL_LENGTH) return trimmed;
    for (const auto& century : PACKED_CENTURIES) {
        if (trimmed[0] != century.letter) continue;
        int year = century.first_year + std::stoi(field(trimmed, PACKED_YEAR));
        return std::to_string(year) + " " +
               trimmed.substr(PACKED_PROVISIONAL_SUFFIX);
    }
    return trimmed;
}

OpticalObservation observation(const std::string& line) {
    OpticalObservation obs;
    obs.object_designation = designation(field(line, DESIGNATION));
    if (line.length() > MPC_NOTE1_COLUMN && line[MPC_DISCOVERY_COLUMN] == '*')
        obs.is_discovery = true;
    obs.note1 = note1(line[MPC_NOTE1_COLUMN]);
    obs.note2 = note2(line[MPC_NOTE2_COLUMN]);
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
