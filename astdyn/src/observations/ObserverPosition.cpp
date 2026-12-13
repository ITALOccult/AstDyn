#include "ObserverPosition.hpp"

#include <algorithm>
#include <cctype>
#include <sstream>

#include "ObservationReaderConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"

namespace astdyn::observations::observer_position {

using namespace reader;

namespace {

/// "- 4255.1515": the MPC leaves blanks between the sign and the digits.
double signed_number(const std::string& line, Column column) {
    std::string text = line.substr(column.start, column.width);
    std::erase(text, ' ');
    return std::stod(text);
}

std::optional<Position> spacecraft_in_mpc_record(const std::string& line) {
    try {
        return spacecraft({signed_number(line, MPC_SPACE_X),
                           signed_number(line, MPC_SPACE_Y),
                           signed_number(line, MPC_SPACE_Z)},
                          line[MPC_SPACE_UNIT_COLUMN]);
    } catch (const std::logic_error&) {
        return std::nullopt;  // std::stod: blank or unreadable coordinate
    }
}

}  // namespace

Position spacecraft(const Coordinates& coordinates, char unit_flag) {
    const double unit_m =
        unit_flag == SPACE_UNIT_AU ? constants::AU * M_PER_KM : M_PER_KM;
    const auto [x, y, z] = coordinates;
    return Position::from_si(x * unit_m, y * unit_m, z * unit_m);
}

std::optional<Position> roving(const std::string& site, time::EpochUTC time) {
    std::istringstream in(site);
    double longitude_deg = 0.0, latitude_deg = 0.0, altitude_m = 0.0;
    if (!(in >> longitude_deg >> latitude_deg >> altitude_m))
        return std::nullopt;
    Observatory place;
    place.position =
        geodeticToGeocentric(longitude_deg * constants::DEG_TO_RAD,
                             latitude_deg * constants::DEG_TO_RAD, altitude_m);
    return place.getPositionGCRF(time);
}

std::optional<Position> in_mpc_record(const std::string& line,
                                      time::EpochUTC time) {
    const char note = line[MPC_NOTE2_COLUMN];
    const std::string roving_notes = MPC_ROVING_NOTES;
    const char first_record_note =
        static_cast<char>(std::toupper(static_cast<unsigned char>(note)));
    if (roving_notes.find(first_record_note) != std::string::npos)
        return roving(line.substr(MPC_ROVING_SITE.start, MPC_ROVING_SITE.width),
                      time);
    return spacecraft_in_mpc_record(line);
}

}  // namespace astdyn::observations::observer_position
