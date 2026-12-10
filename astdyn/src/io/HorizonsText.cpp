#include "HorizonsText.hpp"

#include <cmath>
#include <nlohmann/json.hpp>
#include <regex>
#include <sstream>

#include "HorizonsClientConstants.hpp"
#include "astdyn/core/Constants.hpp"

namespace astdyn::io::horizons {

namespace {

/// Degrees (or hours), minutes and seconds as printed.
struct Sexagesimal {
    std::string units, minutes, seconds;
};

Sexagesimal read_sexagesimal(std::istream& in) {
    Sexagesimal value;
    in >> value.units >> value.minutes >> value.seconds;
    return value;
}

double hours_to_rad(const Sexagesimal& ra) {
    return (std::stod(ra.units) + std::stod(ra.minutes) / MINUTES_PER_UNIT +
            std::stod(ra.seconds) / SECONDS_PER_UNIT) *
           DEG_PER_HOUR * constants::DEG_TO_RAD;
}

// The sign is read from the text: "-00 12 34" has a zero degree field.
double degrees_to_rad(const Sexagesimal& dec) {
    bool is_negative = (dec.units.find('-') != std::string::npos);
    double d_deg = std::abs(std::stod(dec.units));
    double dec_rad = (d_deg + std::stod(dec.minutes) / MINUTES_PER_UNIT +
                      std::stod(dec.seconds) / SECONDS_PER_UNIT) *
                     constants::DEG_TO_RAD;
    return is_negative ? -dec_rad : dec_rad;
}

// The parentheses of the header line are the anchor:
//   JPL/HORIZONS   820987 (2015 BK290)   2026-Jul-15 05:57:57
// the number alone is already known.
std::string designation_in(const std::string& result) {
    static const std::regex re_name(R"(JPL/HORIZONS\s+\S+\s+\(([^)]+)\))");
    std::smatch m;
    if (std::regex_search(result, m, re_name)) return m[1].str();
    return {};
}

// Horizons reports "RAD= n.a." for most small asteroids: without the
// photometric fallback the shadow width and the duration were zero.
double diameter_km_in(const std::string& result, double h_mag) {
    static const std::regex radius_regex(R"(Radius\s*\(km\)\s*=\s*([0-9.]+))");
    static const std::regex diameter_regex(
        R"(Diameter\s*\(km\)\s*=\s*([0-9.]+))");
    std::smatch match;
    if (std::regex_search(result, match, radius_regex))
        return std::stod(match[1]) * 2.0;
    if (std::regex_search(result, match, diameter_regex))
        return std::stod(match[1]);
    if (!(h_mag > 0.0)) return 0.0;
    return PHOTOMETRIC_DIAMETER_KM / std::sqrt(DEFAULT_ALBEDO) *
           std::pow(MAGNITUDE_BASE, MAGNITUDE_EXPONENT * h_mag);
}

}  // namespace

std::string result_text(const std::string& raw) {
    return nlohmann::json::parse(raw)["result"].get<std::string>();
}

std::expected<std::string, HorizonsError> soe_block(
    const std::string& result) {
    size_t start = result.find("$$SOE");
    if (start == std::string::npos)
        return std::unexpected(HorizonsError::TargetNotFound);
    return result.substr(start);
}

std::expected<double, HorizonsError> token_value(const std::string& text,
                                                 const std::string& token) {
    size_t pos = text.find(token);
    if (pos == std::string::npos)
        return std::unexpected(HorizonsError::ParsingError);
    size_t num_pos = text.find_first_of("0123456789+-.", pos + token.length());
    if (num_pos == std::string::npos)
        return std::unexpected(HorizonsError::ParsingError);
    try {
        return std::stod(text.substr(num_pos));
    } catch (...) {
        return std::unexpected(HorizonsError::ParsingError);
    }
}

std::expected<physics::TraditionalElements, HorizonsError> elements_in(
    const std::string& block) {
    auto a = token_value(block, "A =");
    auto ec = token_value(block, "EC=");
    auto in_ = token_value(block, "IN=");
    auto om = token_value(block, "OM=");
    auto w = token_value(block, "W =");
    auto ma = token_value(block, "MA=");
    if (!a || !ec || !in_ || !om || !w || !ma)
        return std::unexpected(HorizonsError::ParsingError);
    return physics::TraditionalElements{*a, *ec, *in_, *om, *w, *ma};
}

std::expected<physics::CartesianComponentsSi, HorizonsError> vectors_in(
    const std::string& block) {
    auto x = token_value(block, " X =");
    auto y = token_value(block, " Y =");
    auto z = token_value(block, " Z =");
    auto vx = token_value(block, " VX=");
    auto vy = token_value(block, " VY=");
    auto vz = token_value(block, " VZ=");
    if (!x || !y || !z || !vx || !vy || !vz)
        return std::unexpected(HorizonsError::ParsingError);
    return physics::CartesianComponentsSi{
        *x * M_PER_KM,  *y * M_PER_KM,  *z * M_PER_KM,
        *vx * M_PER_KM, *vy * M_PER_KM, *vz * M_PER_KM};
}

// Row after $$SOE: date, time, RA (h m s), Dec (d m s), delta [AU].
std::expected<ObserverValues, HorizonsError> observer_values(
    const std::string& result) {
    size_t start = result.find("$$SOE");
    if (start == std::string::npos)
        return std::unexpected(HorizonsError::TargetNotFound);
    size_t line_start = result.find('\n', start);
    std::istringstream iss(result.substr(line_start + 1));
    std::string date, time;
    iss >> date >> time;
    const Sexagesimal ra = read_sexagesimal(iss);
    const Sexagesimal dec = read_sexagesimal(iss);
    double delta;
    iss >> delta;
    return ObserverValues{hours_to_rad(ra), degrees_to_rad(dec), delta};
}

// The \b matters: without it "H\s*=" also matches inside "EPOCH=", earlier
// in the block, and the osculating epoch became the absolute magnitude.
PhysicalProperties physical_properties(const std::string& result) {
    static const std::regex h_regex(R"(\bH\s*=\s*([0-9.]+))");
    PhysicalProperties props;
    props.name = designation_in(result);
    std::smatch match;
    if (std::regex_search(result, match, h_regex))
        props.h_mag = std::stod(match[1]);
    props.diameter_km = diameter_km_in(result, props.h_mag);
    return props;
}

}  // namespace astdyn::io::horizons
