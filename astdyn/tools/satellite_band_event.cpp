/// The occultation event and the DR4 models that satellite_band reads.

#include <cmath>
#include <fstream>
#include <stdexcept>

#include "astdyn/core/Constants.hpp"
#include "satellite_band_parts.hpp"

namespace satellite_band {

namespace constants = astdyn::constants;

json read_event(const Arguments& arguments) {
    std::ifstream in(arguments.events_path);
    if (!in) throw std::runtime_error("cannot open " + arguments.events_path);
    const json root = json::parse(in);
    const auto& events = root.at("events");
    const int index = arguments.event_index;
    if (index < 0 || index >= static_cast<int>(events.size()))
        throw std::runtime_error("event index out of range");
    return events.at(static_cast<std::size_t>(index));
}

EventGeometry event_geometry(const json& event, double radius_km) {
    const double ra_rad = event.at("star").at("ra_h").get<double>() *
                          HOURS_TO_DEG * constants::DEG_TO_RAD;
    const double dec_rad =
        event.at("star").at("dec_deg").get<double>() * constants::DEG_TO_RAD;
    EventGeometry geometry;
    geometry.star_direction_icrf = Eigen::Vector3d(
        std::cos(dec_rad) * std::cos(ra_rad),
        std::cos(dec_rad) * std::sin(ra_rad), std::sin(dec_rad));
    geometry.shadow_velocity_xi_eta =
        Eigen::Vector2d(event.at("elements").at("dx").get<double>(),
                        event.at("elements").at("dy").get<double>());
    geometry.primary_radius_km = radius_km;
    return geometry;
}

/// Besselian dx, dy are in Earth radii per hour.
double shadow_speed_km_s(const json& event) {
    const double speed_er_h =
        std::hypot(event.at("elements").at("dx").get<double>(),
                   event.at("elements").at("dy").get<double>());
    return speed_er_h * constants::R_EARTH_EQUATORIAL / SECONDS_PER_HOUR;
}

double primary_radius_km(const Arguments& arguments, const json& event) {
    if (arguments.radius_km > 0.0) return arguments.radius_km;
    const double diameter_km = event.at("object").value("diameter_km", 0.0);
    if (diameter_km <= 0.0)
        throw std::runtime_error("no diameter in the event: pass --radius-km");
    return diameter_km / 2.0;
}

/// ioccultcalc writes the path error in path widths (errors.path_widths): times
/// the diameter it is the 1-sigma cross-track uncertainty. Zero when the run
/// had no orbit covariance.
double primary_sigma_km(const Arguments& arguments, const json& event) {
    if (arguments.region.primary_path_sigma_km >= 0.0)
        return arguments.region.primary_path_sigma_km;
    const double path_widths =
        event.value("errors", json::object()).value("path_widths", 0.0);
    const double diameter_km = event.at("object").value("diameter_km", 0.0);
    return path_widths * diameter_km;
}

/// ioccultcalc writes the number as a string ("4337"); accept both.
long long asteroid_number(const json& event) {
    const auto& value = event.at("object").at("number");
    if (value.is_number_integer()) return value.get<long long>();
    if (value.is_string() && !value.get<std::string>().empty())
        return std::stoll(value.get<std::string>());
    return 0;
}

std::vector<SatelliteModel> models_of(const Arguments& arguments,
                                      const json& event) {
    const long long number = asteroid_number(event);
    std::vector<SatelliteModel> selected;
    for (const auto& model : read_satellite_models_csv(arguments.models_path)) {
        if (number == 0 || model.number_mp == number) selected.push_back(model);
    }
    if (selected.empty())
        throw std::runtime_error("no DR4 satellite model for this asteroid");
    return selected;
}

}  // namespace satellite_band
