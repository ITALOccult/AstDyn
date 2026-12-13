#include "RWOObserverLine.hpp"

#include <sstream>

#include "ObservationReaderConstants.hpp"

namespace astdyn::observations::rwo_observer {

using namespace reader;

namespace {

bool has_marks(const std::string& line, char type, char technology) {
    return line.size() > RWO_SATELLITE_FLAG_COLUMN &&
           line[RWO_TYPE_COLUMN] == type &&
           line[RWO_SATELLITE_FLAG_COLUMN] == technology;
}

bool is_satellite_position_line(const std::string& line) {
    return has_marks(line, 'S', 's');
}

/// Geocentric equatorial position of the spacecraft, flag 1 = km, 2 = AU (MPC
/// convention), read by COLUMN.
///
/// Splitting on blanks broke on the optional note in column 15: the TESS lines
/// of 2023 carry it ("S s 0 2023 ..."), those of 2021 do not, and every field
/// slid by one -- the date read as the unit flag, "1" as the x coordinate.
/// (316) Goberta's 836 observations of late 2023 came out 50" off.
std::optional<observer_position::Position> spacecraft_position(
    const std::string& line) {
    if (line.size() <= RWO_SPACE_UNIT_COLUMN) return std::nullopt;
    std::istringstream in(line.substr(RWO_SPACE_UNIT_COLUMN + 1));
    double x = 0.0, y = 0.0, z = 0.0;
    if (!(in >> x >> y >> z)) return std::nullopt;
    return observer_position::spacecraft({x, y, z},
                                         line[RWO_SPACE_UNIT_COLUMN]);
}

}  // namespace

bool is_satellite_line(const std::string& line) {
    return has_marks(line, 'S', 'S');
}

// Roving observers (codes 247, 270): an 'O' record with technology 'V',
// followed by an 'O' ... 'v' line with the site.
bool is_observer_line(const std::string& line) {
    return is_satellite_position_line(line) || has_marks(line, 'O', 'v');
}

bool is_needed_by(const std::string& line) {
    return is_satellite_line(line) || has_marks(line, 'O', 'V');
}

std::optional<observer_position::Position> position(const std::string& line,
                                                    time::EpochUTC time) {
    if (is_satellite_position_line(line)) return spacecraft_position(line);
    if (line.size() <= RWO_ROVING_SITE.start) return std::nullopt;
    return observer_position::roving(
        line.substr(RWO_ROVING_SITE.start, RWO_ROVING_SITE.width), time);
}

}  // namespace astdyn::observations::rwo_observer
