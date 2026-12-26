/**
 * @file StationWeightTableFile.cpp
 * @brief The station weight table on disk: one line per station and year,
 *        one per object counted.
 */
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "StationWeightTableConstants.hpp"
#include "astdyn/observations/StationWeightTable.hpp"

namespace astdyn::observations {

namespace {

using namespace station_table;

void require_table_header(std::istream& in, const std::string& path) {
    std::string kind;
    int version = 0;
    in >> kind >> version;
    if (kind != FILE_KIND || version != FILE_VERSION)
        throw std::runtime_error(path + ": not a " + FILE_KIND + " " +
                                 std::to_string(FILE_VERSION) + " file");
}

void read_cell(std::istringstream& fields, StationWeightTable& table) {
    std::string station;
    int year = 0;
    ResidualSums sums;
    if (!(fields >> station >> year >> sums.count >> sums.ra_arcsec2 >>
          sums.dec_arcsec2))
        return;
    // Tables written before the night pairs end here: pairs stay zero.
    ResidualSums pairs;
    if (fields >> pairs.pair_count >> pairs.ra_pairs_arcsec2 >>
        pairs.dec_pairs_arcsec2) {
        sums.pair_count = pairs.pair_count;
        sums.ra_pairs_arcsec2 = pairs.ra_pairs_arcsec2;
        sums.dec_pairs_arcsec2 = pairs.dec_pairs_arcsec2;
    }
    table.add_sums(station, year, sums);
}

void read_object(std::istringstream& fields, StationWeightTable& table) {
    std::string object;
    double mjd_utc = 0.0;
    if (fields >> object >> mjd_utc)
        table.set_last_counted_mjd(object, mjd_utc);
}

/// Writes the line of one cell of the table.
static void write_cell(std::ostream& file,
                       const std::pair<std::string, int>& station_and_year,
                       const ResidualSums& sums) {
    file << CELL_TAG << ' ' << station_and_year.first << ' '
         << station_and_year.second << ' ' << sums.count << ' '
         << std::setprecision(SUM_DECIMALS) << sums.ra_arcsec2 << ' '
         << sums.dec_arcsec2 << ' ' << sums.pair_count << ' '
         << sums.ra_pairs_arcsec2 << ' ' << sums.dec_pairs_arcsec2 << '\n';
}

}  // namespace

StationWeightTable StationWeightTable::read(const std::string& path) {
    StationWeightTable table;
    std::ifstream file(path);
    if (!file) return table;
    require_table_header(file, path);
    for (std::string line; std::getline(file, line);) {
        std::istringstream fields(line);
        std::string tag;
        fields >> tag;
        if (tag == CELL_TAG) read_cell(fields, table);
        if (tag == OBJECT_TAG) read_object(fields, table);
    }
    return table;
}

bool StationWeightTable::write(const std::string& path) const {
    const std::string temporary = path + ".tmp";
    std::ofstream file(temporary);
    file << FILE_KIND << ' ' << FILE_VERSION << '\n'
         << COMMENT << " cell <station> <year> <count> <sum (O-C RA*cos Dec)^2>"
         << " <sum (O-C Dec)^2> <same-night pairs> <sum of their RA"
         << " products> <sum of their Dec products>, arcsec^2\n"
         << COMMENT << " object <id> <MJD UTC of the last one counted>\n"
         << std::fixed;
    for (const auto& cell : cells_) write_cell(file, cell.first, cell.second);
    for (const auto& [object, mjd_utc] : last_counted_mjd_)
        file << OBJECT_TAG << ' ' << object << ' '
             << std::setprecision(MJD_DECIMALS) << mjd_utc << '\n';
    file.close();
    std::error_code error;
    if (!file.fail()) std::filesystem::rename(temporary, path, error);
    return !file.fail() && !error;
}

}  // namespace astdyn::observations
