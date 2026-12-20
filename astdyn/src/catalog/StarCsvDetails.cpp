/**
 * @file StarCsvDetails.cpp
 * @brief The optional columns of a star CSV.
 */
#include "StarCsvDetails.hpp"

namespace astdyn::catalog {
namespace {

using io::CsvTable;

/// Optional columns: what is absent stays absent, not zero.
void read_size(const CsvTable& table, const CsvTable::Row& row,
               StarSize& size) {
    size.diameter_mas = table.number(row, "diameter_mas");
    size.diameter_error_mas = table.number(row, "diameter_error_mas");
    size.radius_flame = table.number(row, "radius_flame");
    size.radius_gspphot = table.number(row, "radius_gspphot");
}

/// duplicated_source as Gaia writes it (True/False) or as 1/0.
std::optional<bool> flag(const CsvTable& table, const CsvTable::Row& row,
                         const std::string& column) {
    const auto text = table.text(row, column);
    if (!text || text->empty()) return std::nullopt;
    return *text == "True" || *text == "true" || *text == "1";
}

}  // namespace

void read_details(const CsvTable& table, const CsvTable::Row& row,
                  StarDetails& details) {
    read_size(table, row, details.size);
    const auto nss = table.integer(row, "non_single_star");
    if (nss) details.multiplicity.non_single_star = static_cast<int>(*nss);
    details.multiplicity.duplicated_source =
        flag(table, row, "duplicated_source");
    details.radial_velocity_km_s = table.number(row, "radial_velocity");
    details.radial_velocity_error_km_s =
        table.number(row, "radial_velocity_error");
}

}  // namespace astdyn::catalog
