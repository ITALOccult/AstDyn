/**
 * @file CsvTable.hpp
 * @brief Minimal reader for comma-separated tables with a header row.
 *
 * Used for the local input files of ioccultcalc (stars, asteroid data). The
 * header names the columns, so their order does not matter. Blank lines and
 * lines starting with '#' are skipped; fields are trimmed and may be enclosed
 * in double quotes; Windows (CRLF) line ends are accepted. An empty field, or
 * "null" / "nan" in any letter case, counts as a missing value.
 */

#ifndef ASTDYN_IO_CSVTABLE_HPP
#define ASTDYN_IO_CSVTABLE_HPP

#include <cstdint>
#include <istream>
#include <optional>
#include <string>
#include <vector>

namespace astdyn::io {

/** @brief Header and rows of the table, as text. */
class CsvRows {
public:
    struct Row {
        std::vector<std::string> fields;
        int line_number = 0;  ///< 1-based line in the source, for messages
    };

    /// Reads the whole table. Throws std::runtime_error if the stream has no
    /// header or a row has more fields than the header.
    CsvRows(std::istream& input, std::string source_name);

    [[nodiscard]] const std::vector<Row>& rows() const noexcept {
        return rows_;
    }
    [[nodiscard]] bool has_column(const std::string& name) const;

    [[nodiscard]] const std::string& source_name() const noexcept {
        return source_name_;
    }

protected:
    /// First line: header (lower-case names); then one data row.
    void add_line(std::vector<std::string> fields, int line_number);
    [[nodiscard]] int column_index(const std::string& name) const;

    std::string source_name_;
    std::vector<std::string> header_;
    std::vector<Row> rows_;
};

class CsvTable : public CsvRows {
public:
    using CsvRows::CsvRows;

    /// Opens and reads @p path; throws std::runtime_error if it cannot.
    [[nodiscard]] static CsvTable from_file(const std::string& path);

    /// Throws std::runtime_error listing the missing ones.
    void require_columns(const std::vector<std::string>& names) const;

    /// Text of a field; nullopt when the column is absent or the value missing.
    [[nodiscard]] std::optional<std::string> text(
        const Row& row, const std::string& column) const;

    /// Numeric value of a field; nullopt when missing, std::runtime_error when
    /// present but not a number.
    [[nodiscard]] std::optional<double> number(const Row& row,
                                               const std::string& column) const;
    [[nodiscard]] std::optional<std::int64_t> integer(
        const Row& row, const std::string& column) const;

private:
    [[nodiscard]] std::string location(const Row& row,
                                       const std::string& column) const;
};

}  // namespace astdyn::io

#endif  // ASTDYN_IO_CSVTABLE_HPP
