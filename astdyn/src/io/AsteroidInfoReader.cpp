#include "astdyn/io/AsteroidInfoReader.hpp"
#include "astdyn/io/CsvTable.hpp"

#include <stdexcept>

namespace astdyn::io {

namespace {

std::string row_location(const CsvTable& table, const CsvTable::Row& row) {
    return table.source_name() + ", line " + std::to_string(row.line_number);
}

std::optional<double> non_negative(const CsvTable& table,
                                   const CsvTable::Row& row,
                                   const std::string& column) {
    const auto value = table.number(row, column);
    if (value && *value < 0.0)
        throw std::runtime_error(row_location(table, row) + ": " + column +
                                 " is negative");
    return value;
}

AsteroidInfo info_from_row(const CsvTable& table, const CsvTable::Row& row) {
    AsteroidInfo info;
    const auto number = table.text(row, "number");
    if (!number)
        throw std::runtime_error(row_location(table, row) +
                                 ": number is empty");
    info.number = *number;
    info.name = table.text(row, "name").value_or("");
    info.diameter_km = non_negative(table, row, "diameter");
    info.diameter_error_km = non_negative(table, row, "diameter_error");
    return info;
}

std::map<std::string, AsteroidInfo> info_from_table(const CsvTable& table) {
    table.require_columns({"number"});
    std::map<std::string, AsteroidInfo> by_number;
    for (const auto& row : table.rows()) {
        AsteroidInfo info = info_from_row(table, row);
        const std::string number = info.number;
        if (!by_number.emplace(number, std::move(info)).second)
            throw std::runtime_error(row_location(table, row) + ": asteroid " +
                                     number + " repeated");
    }
    return by_number;
}

}  // namespace

std::map<std::string, AsteroidInfo> read_asteroid_info_csv(
    std::istream& input, const std::string& source_name) {
    return info_from_table(CsvTable(input, source_name));
}

std::map<std::string, AsteroidInfo> read_asteroid_info_csv(
    const std::string& path) {
    return info_from_table(CsvTable::from_file(path));
}

}  // namespace astdyn::io
