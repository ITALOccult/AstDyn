#include "astdyn/io/CsvTable.hpp"
#include "astdyn/io/PathUtils.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace astdyn::io {

namespace {

std::string trimmed(const std::string& text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    const auto last = text.find_last_not_of(" \t\r\n");
    std::string field = text.substr(first, last - first + 1);
    const bool is_quoted =
        field.size() >= 2 && field.front() == '"' && field.back() == '"';
    return is_quoted ? field.substr(1, field.size() - 2) : field;
}

std::vector<std::string> split_fields(const std::string& line) {
    std::vector<std::string> fields;
    std::string field;
    bool is_inside_quotes = false;
    for (const char c : line) {
        if (c == '"') is_inside_quotes = !is_inside_quotes;
        if (c == ',' && !is_inside_quotes) {
            fields.push_back(trimmed(field));
            field.clear();
        } else {
            field += c;
        }
    }
    fields.push_back(trimmed(field));
    return fields;
}

std::string lower_case(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return text;
}

bool is_missing_value(const std::string& field) {
    const std::string value = lower_case(field);
    return value.empty() || value == "null" || value == "nan" || value == "--";
}

bool is_skipped_line(const std::string& line) {
    const std::string content = trimmed(line);
    return content.empty() || content.front() == '#';
}

// std::stod follows the C locale of the process; a comma-decimal locale
// would misread "1.5". A stream imbued with the classic locale does not.
std::optional<double> parse_classic_double(const std::string& text) {
    std::istringstream stream(text);
    stream.imbue(std::locale::classic());
    double value = 0.0;
    stream >> value;
    if (stream.fail()) return std::nullopt;
    stream >> std::ws;
    if (!stream.eof()) return std::nullopt;
    return value;
}

/// Removes a UTF-8 byte-order mark (Excel, .NET StreamWriter): it would
/// become part of the first column name, which then is never found.
void strip_byte_order_mark(std::string& line) {
    const std::string bom = "\xEF\xBB\xBF";
    if (line.rfind(bom, 0) == 0) line.erase(0, bom.size());
}

std::runtime_error not_an_integer(const std::string& where,
                                  const std::string& field) {
    return std::runtime_error(where + ": '" + field + "' is not an integer");
}

}  // namespace

CsvTable::CsvTable(std::istream& input, std::string source_name)
    : source_name_(std::move(source_name)) {
    std::string line;
    int line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        if (line_number == 1) strip_byte_order_mark(line);
        if (!is_skipped_line(line)) add_line(split_fields(line), line_number);
    }
    if (header_.empty())
        throw std::runtime_error(source_name_ + ": no header row");
}

void CsvTable::add_line(std::vector<std::string> fields, int line_number) {
    if (header_.empty()) {
        for (auto& name : fields) header_.push_back(lower_case(name));
        return;
    }
    if (fields.size() > header_.size())
        throw std::runtime_error(source_name_ + ", line " +
                                 std::to_string(line_number) +
                                 ": more fields than columns in the header");
    rows_.push_back({std::move(fields), line_number});
}

CsvTable CsvTable::from_file(const std::string& path) {
    std::ifstream file(expand_home(path));
    if (!file) throw std::runtime_error("cannot open " + path);
    return CsvTable(file, path);
}

int CsvTable::column_index(const std::string& name) const {
    const auto it = std::find(header_.begin(), header_.end(), lower_case(name));
    return it == header_.end() ? -1 : static_cast<int>(it - header_.begin());
}

bool CsvTable::has_column(const std::string& name) const {
    return column_index(name) >= 0;
}

void CsvTable::require_columns(const std::vector<std::string>& names) const {
    std::string missing;
    for (const auto& name : names)
        if (!has_column(name)) missing += (missing.empty() ? "" : ", ") + name;
    if (!missing.empty())
        throw std::runtime_error(source_name_ + ": missing column(s) " +
                                 missing);
}

std::optional<std::string> CsvTable::text(const Row& row,
                                          const std::string& column) const {
    const int index = column_index(column);
    if (index < 0 || index >= static_cast<int>(row.fields.size()))
        return std::nullopt;
    const std::string& field = row.fields[static_cast<std::size_t>(index)];
    if (is_missing_value(field)) return std::nullopt;
    return field;
}

std::string CsvTable::location(const Row& row,
                               const std::string& column) const {
    return source_name_ + ", line " + std::to_string(row.line_number) +
           ", column " + column;
}

std::optional<double> CsvTable::number(const Row& row,
                                       const std::string& column) const {
    const auto field = text(row, column);
    if (!field) return std::nullopt;
    const auto value = parse_classic_double(*field);
    if (!value || !std::isfinite(*value))
        throw std::runtime_error(location(row, column) + ": '" + *field +
                                 "' is not a number");
    return value;
}

std::optional<std::int64_t> CsvTable::integer(const Row& row,
                                              const std::string& column) const {
    const auto field = text(row, column);
    if (!field) return std::nullopt;
    try {
        std::size_t used = 0;
        const long long value = std::stoll(*field, &used);
        if (used == field->size()) return static_cast<std::int64_t>(value);
    } catch (const std::exception&) {
        throw not_an_integer(location(row, column), *field);
    }
    throw not_an_integer(location(row, column), *field);
}

}  // namespace astdyn::io
