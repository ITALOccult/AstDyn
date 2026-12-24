#include "astdyn/shape/DamitTables.hpp"

#include "ShapeConstants.hpp"
#include "astdyn/io/CsvTable.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace astdyn::shape {

namespace {

using io::CsvTable;

/// A title of the references table can span lines: the line ends inside
/// quotes become spaces, since CsvTable reads one row per line.
std::string joined_quoted_lines(std::istream& input) {
    std::string text;
    bool is_inside_quotes = false;
    for (char c = 0; input.get(c);) {
        if (c == '"') is_inside_quotes = !is_inside_quotes;
        const bool is_line_end = c == '\n' || c == '\r';
        text += is_inside_quotes && is_line_end ? ' ' : c;
    }
    return text;
}

CsvTable table(const std::string& directory, const std::string& name) {
    const std::string path = directory + "/" + name + ".csv";
    std::ifstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error("cannot open " + path);
    std::istringstream text(joined_quoted_lines(file));
    return CsvTable(text, path);
}

/// One unit of the last digit: 0.001 for "5.342", 1 for "12".
double last_digit_unit(const std::string& number) {
    const auto point = number.find('.');
    if (point == std::string::npos) return 1.0;
    return std::pow(DECIMAL_BASE,
                    -static_cast<double>(number.size() - point - 1));
}

ListedModel listed_model(const CsvTable& models, const CsvTable::Row& row) {
    const auto text = [&](const char* column) {
        return models.text(row, column).value_or("");
    };
    ListedModel model;
    model.info.id = text("id");
    model.info.is_calibrated = text("calibrated_size") == "1";
    model.info.size = {models.number(row, "equiv_diameter").value_or(0.0),
                       models.number(row, "equiv_diameter_err").value_or(0.0)};
    model.info.period_unit_h = last_digit_unit(text("period"));
    model.info.version = text("version").substr(0, DATE_LENGTH);
    model.info.quality = text("quality_flag");
    model.yorp_rad_day2 = models.number(row, "yorp").value_or(0.0);
    return model;
}

/// "Durech et al. (2011), Icarus 214, 652-670" by reference id.
std::map<std::string, std::string> citations(const std::string& directory) {
    const CsvTable references = table(directory, "references");
    references.require_columns({"id", "author_short", "year"});
    std::map<std::string, std::string> by_id;
    for (const auto& row : references.rows()) {
        const auto text = [&](const char* column) {
            return references.text(row, column).value_or("");
        };
        std::string citation =
            text("author_short") + " (" + text("year") + ")";
        for (const char* column : {"journal", "volume", "page"})
            if (!text(column).empty()) citation += ", " + text(column);
        by_id[text("id")] = citation;
    }
    return by_id;
}

void add_references(const std::string& directory,
                    std::vector<ListedModel>& models) {
    const auto by_id = citations(directory);
    const CsvTable links = table(directory, "asteroid_models_references");
    links.require_columns({"asteroid_model_id", "reference_id"});
    for (const auto& row : links.rows())
        for (auto& model : models) {
            if (links.text(row, "asteroid_model_id") != model.info.id) continue;
            const auto citation =
                by_id.find(links.text(row, "reference_id").value_or(""));
            if (citation != by_id.end())
                model.info.references.push_back(citation->second);
        }
}

/// DAMIT's own id of an asteroid; empty when it is not there.
std::string damit_id(const std::string& directory,
                     const std::string& asteroid_number) {
    const CsvTable asteroids = table(directory, "asteroids");
    asteroids.require_columns({"id", "number"});
    const auto& rows = asteroids.rows();
    const auto row =
        std::find_if(rows.begin(), rows.end(), [&](const CsvTable::Row& r) {
            return asteroids.text(r, "number") == asteroid_number;
        });
    if (row == rows.end()) return "";
    return asteroids.text(*row, "id").value_or("");
}

}  // namespace

ModelListing listed_models(const std::string& directory,
                           const std::string& asteroid_number) {
    const std::string asteroid_id = damit_id(directory, asteroid_number);
    if (asteroid_id.empty()) return {};
    const CsvTable models = table(directory, "asteroid_models");
    models.require_columns({"id", "asteroid_id", "period", "calibrated_size"});
    ModelListing listing{true, {}};
    for (const auto& row : models.rows())
        if (models.text(row, "asteroid_id") == asteroid_id)
            listing.models.push_back(listed_model(models, row));
    add_references(directory, listing.models);
    return listing;
}

}  // namespace astdyn::shape
