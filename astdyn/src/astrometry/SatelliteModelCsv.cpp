/**
 * @file SatelliteModelCsv.cpp
 * @brief Reading the Gaia binary-candidate satellite models from CSV.
 */
#include "astdyn/astrometry/SatelliteSearchRegion.hpp"

#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>

namespace astdyn::astrometry::satellite {

namespace {

using Record = std::map<std::string, std::string>;

std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    for (std::string field; std::getline(stream, field, ',');)
        fields.push_back(field);
    if (!line.empty() && line.back() == ',') fields.emplace_back();
    return fields;
}

std::optional<double> optional_number(const Record& record,
                                      const std::string& column) {
    const auto it = record.find(column);
    if (it == record.end() || it->second.empty() || it->second == "null")
        return std::nullopt;
    const double value = std::stod(it->second);
    if (!std::isfinite(value)) return std::nullopt;
    return value;
}

double required_number(const Record& record, const std::string& column) {
    const auto value = optional_number(record, column);
    if (!value)
        throw std::runtime_error("Gaia satellite model: missing " + column);
    return *value;
}

std::optional<SeparationInterval> interval(const Record& record,
                                           const std::string& index) {
    const auto mean_rel = optional_number(record, "rel_separation" + index);
    if (!mean_rel || *mean_rel <= 0.0) return std::nullopt;
    const auto sigma_rel =
        optional_number(record, "rel_separation" + index + "_error");
    return SeparationInterval{*mean_rel, sigma_rel.value_or(0.0)};
}

SatelliteModel to_model(const Record& record) {
    SatelliteModel model;
    model.number_mp =
        static_cast<long long>(required_number(record, "number_mp"));
    model.model_number =
        static_cast<int>(optional_number(record, "model_number").value_or(0));
    model.pole_lon_ecl_deg = optional_number(record, "pole_long");
    model.pole_lat_ecl_deg = optional_number(record, "pole_lat");
    model.weight = std::max(
        1, static_cast<int>(optional_number(record, "weight").value_or(1)));
    model.interval1 = interval(record, "1");
    model.interval2 = interval(record, "2");
    model.min_rel_separation =
        optional_number(record, "min_rel_separation").value_or(0.0);
    model.max_rel_separation =
        optional_number(record, "max_rel_separation").value_or(0.0);
    model.size_ratio1 = optional_number(record, "k1");
    model.size_ratio2 = optional_number(record, "k2");
    return model;
}

Record to_record(const std::vector<std::string>& header,
                 const std::vector<std::string>& fields) {
    Record record;
    for (std::size_t i = 0; i < header.size() && i < fields.size(); ++i)
        record[header[i]] = fields[i];
    return record;
}

}  // namespace

std::vector<SatelliteModel> read_satellite_models_csv(const std::string& path) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Gaia satellite model: cannot open " + path);
    std::string line;
    if (!std::getline(in, line)) return {};
    const auto header = split_csv(line);
    std::vector<SatelliteModel> models;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        models.push_back(to_model(to_record(header, split_csv(line))));
    }
    return models;
}

}  // namespace astdyn::astrometry::satellite
