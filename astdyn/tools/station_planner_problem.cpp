/// The planning problem: sizes, uncertainties, satellite and fixed sites.

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "astdyn/astrometry/SatelliteSearchRegion.hpp"
#include "astdyn/core/Constants.hpp"
#include "station_planner_parts.hpp"

namespace station_planner {

namespace {

namespace satellite = astdyn::astrometry::satellite;
using astdyn::astrometry::Angle;

BodyKnowledge primary_of(const Arguments& arguments, const json& event) {
    BodyKnowledge primary = arguments.primary;
    const double event_diameter_km =
        event.at("object").value("diameter_km", 0.0);
    if (primary.diameter_km < 0.0) primary.diameter_km = event_diameter_km;
    if (primary.diameter_km <= 0.0)
        throw std::runtime_error("no diameter in the event: --diameter-km");
    // ioccultcalc writes the path error in path widths; zero means the run
    // had no orbit covariance, not a perfect orbit.
    if (primary.offset_sigma_km < 0.0)
        primary.offset_sigma_km =
            event.value("errors", json::object()).value("path_widths", 0.0) *
            event_diameter_km;
    if (primary.offset_sigma_km <= 0.0 && arguments.primary.offset_sigma_km < 0)
        throw std::runtime_error(
            "no path uncertainty in the event: --primary-sigma-km");
    return primary;
}

Eigen::Vector3d star_direction(const json& star) {
    const double ra_rad = star.at("ra_h").get<double>() * HOURS_TO_DEG *
                          astdyn::constants::DEG_TO_RAD;
    const double dec_rad =
        star.at("dec_deg").get<double>() * astdyn::constants::DEG_TO_RAD;
    return {std::cos(dec_rad) * std::cos(ra_rad),
            std::cos(dec_rad) * std::sin(ra_rad), std::sin(dec_rad)};
}

satellite::EventGeometry geometry_of(const json& event, double radius_km) {
    const auto& elements = event.at("elements");
    return {star_direction(event.at("star")),
            {elements.at("dx").get<double>(), elements.at("dy").get<double>()},
            radius_km};
}

/// Satellite draws from the Gaia DR4 models, relative to the primary.
std::vector<SatelliteDraw> gaia_draws(const Arguments& arguments,
                                      const json& event, double radius_km) {
    if (arguments.files.satellite_models.empty()) return {};
    satellite::RegionOptions region;
    region.sample_count = arguments.scenarios.scenario_count;
    region.separation_sigma_scale = DR4_SIGMA_SCALE;
    region.seed = arguments.scenarios.seed;
    const auto models =
        satellite::read_satellite_models_csv(arguments.files.satellite_models);
    std::vector<SatelliteDraw> draws;
    for (const auto& sample : satellite::sample_satellite_offsets(
             models, geometry_of(event, radius_km), region))
        draws.push_back({sample.cross_track_km, sample.satellite_radius_km});
    return draws;
}

/// The next number of a CSV row; nothing when the field is missing or empty.
std::optional<double> next_number(std::istream& row) {
    std::string field;
    if (!std::getline(row, field, ',') || field.empty()) return std::nullopt;
    return std::stod(field);
}

FixedSite fixed_site(const std::string& line, const ShadowTrack& track,
                     double clear_probability) {
    std::istringstream row(line);
    FixedSite fixed;
    std::getline(row, fixed.name, ',');
    const auto latitude_deg = next_number(row);
    const auto longitude_deg = next_number(row);
    if (!latitude_deg || !longitude_deg)
        throw std::runtime_error(
            "sites: name,latitude,longitude[,height_m[,clear_probability]]");
    fixed.site = {Angle::from_deg(*latitude_deg),
                  Angle::from_deg(*longitude_deg),
                  next_number(row).value_or(0.0)};
    fixed.clear_probability = next_number(row).value_or(clear_probability);
    fixed.pass = track.site_pass(fixed.site);
    return fixed;
}

/// Lines that are empty or start with '#' are skipped.
std::vector<FixedSite> read_sites(const Arguments& arguments,
                                  const ShadowTrack& track) {
    if (arguments.files.sites.empty()) return {};
    std::ifstream in(arguments.files.sites);
    if (!in) throw std::runtime_error("cannot open " + arguments.files.sites);
    std::vector<FixedSite> sites;
    for (std::string line; std::getline(in, line);) {
        if (line.empty() || line.front() == '#') continue;
        sites.push_back(
            fixed_site(line, track, arguments.plan.success_probability));
    }
    return sites;
}

/// The Gaia satellites have many sizes: only the primary sets the default.
double default_separation_km(const Problem& problem) {
    double smallest_km = problem.primary.diameter_km;
    if (problem.satellite)
        smallest_km = std::min(smallest_km, problem.satellite->diameter_km);
    return smallest_km * SEPARATION_PER_DIAMETER;
}

}  // namespace

Problem problem_of(const Arguments& arguments, const json& event,
                   const ShadowTrack& track) {
    Problem problem;
    problem.primary = primary_of(arguments, event);
    if (arguments.satellite.diameter_km > 0.0)
        problem.satellite = arguments.satellite;
    problem.gaia_satellite =
        gaia_draws(arguments, event, problem.primary.diameter_km / 2.0);
    problem.sites = read_sites(arguments, track);
    problem.options = arguments.plan;
    problem.scenarios = arguments.scenarios;
    if (problem.options.minimum_separation_km <= 0.0)
        problem.options.minimum_separation_km = default_separation_km(problem);
    const bool has_satellite =
        problem.satellite || !problem.gaia_satellite.empty();
    if (problem.options.goal.satellite > 0 && !has_satellite)
        throw std::runtime_error(
            "a goal on the satellite needs --satellite-diameter-km or "
            "--satellite-models");
    return problem;
}

}  // namespace station_planner
