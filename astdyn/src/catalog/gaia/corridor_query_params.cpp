#include <astdyn/catalog/gaia/types.h>

#include <cctype>
#include <cmath>
#include <iomanip>
#include <optional>
#include <sstream>

namespace ioc::gaia {

namespace {

namespace k = type_constants;

// A minimal reader for the corridor-query JSON written by toJSON.

bool is_blank(char c) { return c == ' ' || c == '\t' || c == '\n'; }

bool is_number_char(char c) {
    return std::isdigit(c) || c == '.' || c == '-' || c == '+' || c == 'e' ||
           c == 'E';
}

/// Index of the first non-blank character after "key":, if any.
std::optional<size_t> value_start(const std::string& json,
                                  const std::string& key) {
    size_t pos = json.find("\"" + key + "\"");
    if (pos == std::string::npos) return std::nullopt;
    pos = json.find(":", pos);
    if (pos == std::string::npos) return std::nullopt;
    pos++;
    while (pos < json.size() && is_blank(json[pos])) pos++;
    if (pos >= json.size()) return std::nullopt;
    return pos;
}

std::string string_value_at(const std::string& json, size_t opening_quote) {
    const size_t start = opening_quote + 1;
    const size_t end = json.find("\"", start);
    if (end == std::string::npos) return "";
    return json.substr(start, end - start);
}

std::string number_value_at(const std::string& json, size_t start) {
    size_t end = start;
    while (end < json.size() && is_number_char(json[end])) end++;
    return json.substr(start, end - start);
}

/// The text of the value of "key" (string or number); empty if missing.
std::string extractValue(const std::string& json, const std::string& key) {
    const auto start = value_start(json, key);
    if (!start) return "";
    if (json[*start] == '"') return string_value_at(json, *start);
    return number_value_at(json, *start);
}

/// The "[...]" text of the "path" array, if any.
std::optional<std::string> path_text(const std::string& json) {
    size_t pos = json.find("\"path\"");
    if (pos == std::string::npos) return std::nullopt;
    pos = json.find("[", pos);
    if (pos == std::string::npos) return std::nullopt;
    const size_t end = json.find("]", pos);
    if (end == std::string::npos) return std::nullopt;
    return json.substr(pos, end - pos + 1);
}

std::optional<CelestialPoint> point_from(const std::string& object) {
    const std::string ra_str = extractValue(object, "ra");
    const std::string dec_str = extractValue(object, "dec");
    if (ra_str.empty() || dec_str.empty()) return std::nullopt;
    CelestialPoint point;
    point.ra = std::stod(ra_str);
    point.dec = std::stod(dec_str);
    return point;
}

/// The points of the path: objects with both "ra" and "dec".
std::vector<CelestialPoint> extractPath(const std::string& json) {
    std::vector<CelestialPoint> path;
    const auto text = path_text(json);
    if (!text) return path;
    size_t obj_start = 0;
    while ((obj_start = text->find("{", obj_start)) != std::string::npos) {
        const size_t obj_end = text->find("}", obj_start);
        if (obj_end == std::string::npos) break;
        const auto object = text->substr(obj_start, obj_end - obj_start + 1);
        if (const auto point = point_from(object)) path.push_back(*point);
        obj_start = obj_end + 1;
    }
    return path;
}

double angularDistancePoints(double ra1, double dec1, double ra2, double dec2) {
    constexpr double DEG_TO_RAD = M_PI / k::HALF_TURN_DEG;
    double dra = (ra2 - ra1) * DEG_TO_RAD;
    double ddec = (dec2 - dec1) * DEG_TO_RAD;
    double a = std::sin(ddec / 2.0) * std::sin(ddec / 2.0) +
               std::cos(dec1 * DEG_TO_RAD) * std::cos(dec2 * DEG_TO_RAD) *
                   std::sin(dra / 2.0) * std::sin(dra / 2.0);
    double c = 2.0 * std::atan2(std::sqrt(a), std::sqrt(1.0 - a));
    return c / DEG_TO_RAD;
}

void read_number(const std::string& json, const std::string& key,
                 double& target) {
    const std::string text = extractValue(json, key);
    if (!text.empty()) target = std::stod(text);
}

}  // namespace

CorridorQueryParams CorridorQueryParams::fromJSON(const std::string& json) {
    CorridorQueryParams params;
    params.path = extractPath(json);
    read_number(json, "width", params.width);
    read_number(json, "max_magnitude", params.max_magnitude);
    read_number(json, "min_parallax", params.min_parallax);
    const std::string results_str = extractValue(json, "max_results");
    if (!results_str.empty()) params.max_results = std::stoull(results_str);
    return params;
}

std::string CorridorQueryParams::toJSON() const {
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(k::JSON_DECIMALS);
    ss << "{\n";
    ss << "  \"path\": [\n";
    for (size_t i = 0; i < path.size(); ++i) {
        ss << "    {\"ra\": " << path[i].ra << ", \"dec\": " << path[i].dec
           << "}";
        if (i < path.size() - 1) ss << ",";
        ss << "\n";
    }
    ss << "  ],\n";
    ss << "  \"width\": " << width << ",\n";
    ss << "  \"max_magnitude\": " << max_magnitude << ",\n";
    ss << "  \"min_parallax\": " << min_parallax << ",\n";
    ss << "  \"max_results\": " << max_results << "\n";
    ss << "}";
    return ss.str();
}

double CorridorQueryParams::getPathLength() const {
    double length = 0.0;
    for (size_t i = 1; i < path.size(); ++i) {
        length += angularDistancePoints(path[i - 1].ra, path[i - 1].dec,
                                        path[i].ra, path[i].dec);
    }
    return length;
}

}  // namespace ioc::gaia
