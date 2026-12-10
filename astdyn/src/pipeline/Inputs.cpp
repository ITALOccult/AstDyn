#include "astdyn/pipeline/Inputs.hpp"

#include "astdyn/catalog/GaiaDR3Catalog.hpp"
#include "astdyn/catalog/StarCsvReader.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace astdyn::pipeline {

namespace {

std::vector<std::string> list_segments(const std::string& specification) {
    std::vector<std::string> segments;
    std::string segment;
    if (specification[0] == '@') {
        std::ifstream file(specification.substr(1));
        while (std::getline(file, segment)) {
            if (!segment.empty()) segments.push_back(segment);
        }
        return segments;
    }
    std::stringstream stream(specification);
    while (std::getline(stream, segment, ',')) {
        if (!segment.empty()) segments.push_back(segment);
    }
    return segments;
}

/// "100-120" -> 100..120; anything else -> the segment itself.
void append_segment(const std::string& segment, std::vector<std::string>& ids) {
    const std::size_t dash_position = segment.find('-');
    const bool is_range = dash_position != std::string::npos && dash_position > 0
                       && dash_position < segment.length() - 1;
    if (!is_range) {
        ids.push_back(segment);
        return;
    }
    try {
        int first_id = std::stoi(segment.substr(0, dash_position));
        int last_id = std::stoi(segment.substr(dash_position + 1));
        if (first_id > last_id) std::swap(first_id, last_id);
        for (int id = first_id; id <= last_id; ++id) ids.push_back(std::to_string(id));
    } catch (...) {
        ids.push_back(segment);
    }
}

std::string trimmed(const std::string& text) {
    const auto first = text.find_first_not_of(" \t");
    if (first == std::string::npos) return {};
    const auto last = text.find_last_not_of(" \t");
    return text.substr(first, last - first + 1);
}

std::optional<double> calendar_to_jd(const std::string& specification) {
    const bool is_calendar = (specification.find('-') != std::string::npos && specification.size() >= 8)
                          || specification.find(' ') != std::string::npos;
    if (!is_calendar) return std::nullopt;
    std::string normalized = specification;
    for (char& character : normalized) {
        if (character == '-' || character == '/') character = ' ';
    }
    std::istringstream stream(normalized);
    int year = 0, month = 0;
    double day = 1.0;
    stream >> year >> month >> day;
    if (year <= 0 || month <= 0) return std::nullopt;
    const int whole_day = static_cast<int>(day);
    return time::mjd_to_jd(time::calendar_to_mjd(year, month, whole_day, day - whole_day));
}

} // namespace

std::vector<std::string> parse_asteroid_list(const std::string& specification) {
    std::vector<std::string> ids;
    if (specification.empty()) return ids;
    for (const auto& segment : list_segments(specification)) append_segment(segment, ids);
    return ids;
}

double parse_epoch_to_jd(const std::string& specification_in) {
    const std::string specification = trimmed(specification_in);
    if (specification.empty()) return 0.0;
    if (specification.rfind("jd:", 0) == 0) return std::stod(specification.substr(3));
    if (specification.rfind("mjd:", 0) == 0) return time::mjd_to_jd(std::stod(specification.substr(4)));
    if (const auto jd = calendar_to_jd(specification)) return *jd;
    constexpr double kSmallestJulianDate = 2400000.0;
    const double value = std::stod(specification);
    return (value >= kSmallestJulianDate) ? value : time::mjd_to_jd(value);
}

StarSelection parse_star_selection(const std::string& value) {
    if (value.empty()) return {};
    const std::string star_path = io::expand_home(value);
    if (std::filesystem::is_regular_file(star_path)) return {star_path, std::nullopt};
    const bool is_source_id = value.find_first_not_of("0123456789") == std::string::npos;
    if (!is_source_id)
        throw std::runtime_error("--star: '" + value + "' is neither an existing file nor a Gaia source_id");
    return {"", value};
}

std::vector<catalog::Star> load_star_csv(const std::string& path) {
    return catalog::read_gaia_star_csv(io::expand_home(path));
}

void use_star_list(std::vector<catalog::Star> stars) {
    catalog::GaiaDR3Catalog::initialize_from_stars(std::move(stars));
}

void use_star_catalog(const std::string& catalog_json) {
    catalog::GaiaDR3Catalog::initialize(catalog_json);
}

void initialize_stars(const StarSelection& selection, const std::string& catalog_json) {
    if (selection.star_file.empty()) {
        use_star_catalog(catalog_json);
        return;
    }
    auto stars = load_star_csv(selection.star_file);
    std::cout << "[stelle] " << stars.size() << " stelle da " << selection.star_file
              << " (nessun catalogo, nessun accesso all'archivio Gaia)\n";
    use_star_list(std::move(stars));
}

void shutdown_stars() { catalog::GaiaDR3Catalog::shutdown(); }

} // namespace astdyn::pipeline
