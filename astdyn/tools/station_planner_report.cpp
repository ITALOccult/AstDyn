/// The station_planner report as text and JSON.

#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>

#include "station_planner_parts.hpp"

namespace station_planner {

namespace {

using astdyn::astrometry::Angle;

/// Places on the ground where a station can stand, one per wanted longitude.
json places_json(const Report& report, double cross_track_km) {
    json places = json::array();
    const auto& ground = report.arguments.ground;
    for (const double longitude_deg : ground.longitudes_deg) {
        const auto crossing = report.track.crossing(
            {cross_track_km, ground.height_m}, Angle::from_deg(longitude_deg));
        if (!crossing) continue;
        places.push_back(
            {{"latitude_deg", crossing->site.latitude.to_deg()},
             {"longitude_deg", longitude_deg},
             {"ut", clock_ut(report.elements, crossing->hours)},
             {"star_altitude_deg",
              report.track.site_pass(crossing->site).star_altitude_deg}});
    }
    return places;
}

json mobile_json(const Report& report) {
    json stations = json::array();
    const auto& result = report.result;
    for (std::size_t i = 0; i < result.mobile.size(); ++i) {
        const double offset_km = result.mobile[i].cross_track_km;
        stations.push_back(
            {{"cross_track_km", offset_km},
             {"primary_probability", result.mobile_odds[i].primary},
             {"satellite_probability", result.mobile_odds[i].satellite},
             {"places", places_json(report, offset_km)}});
    }
    return stations;
}

json sites_json(const Report& report) {
    json sites = json::array();
    for (std::size_t i = 0; i < report.problem.sites.size(); ++i) {
        const auto& fixed = report.problem.sites[i];
        const auto& odds = report.result.site_odds[i];
        sites.push_back({{"name", fixed.name},
                         {"cross_track_km", fixed.pass.cross_track_km},
                         {"ut", clock_ut(report.elements, fixed.pass.hours)},
                         {"star_altitude_deg", fixed.pass.star_altitude_deg},
                         {"clear_probability", fixed.clear_probability},
                         {"primary_probability", odds.primary},
                         {"satellite_probability", odds.satellite}});
    }
    return sites;
}

void print_goal(const Report& report) {
    const auto& options = report.problem.options;
    std::cout << std::fixed << std::setprecision(PROBABILITY_DIGITS)
              << "goal: at least " << options.goal.primary
              << " chord(s) of the primary and " << options.goal.satellite
              << " of the satellite\n"
              << "clear sky and working equipment: "
              << options.success_probability << " per station, independent\n"
              << "probability of the goal: " << report.result.goal_probability
              << " (fixed sites alone: "
              << report.result.sites_alone_probability << ")\n"
              << "probability by number of mobile stations:";
    for (const auto& [count, probability] : report.result.by_count)
        std::cout << "  " << count << " -> " << probability;
    std::cout << "\n";
}

/// Offset, then the odds with a clear sky; reads the JSON of one station.
void print_station(const json& station) {
    std::cout << std::setw(COLUMN_WIDTH) << std::setprecision(DISTANCE_DIGITS)
              << station.at("cross_track_km").get<double>()
              << std::setprecision(PROBABILITY_DIGITS)
              << std::setw(COLUMN_WIDTH)
              << station.at("primary_probability").get<double>()
              << std::setw(COLUMN_WIDTH)
              << station.at("satellite_probability").get<double>();
}

void print_mobile(const json& stations) {
    std::cout << "mobile stations (km from the central line, + = left of the "
                 "motion; odds with a clear sky)\n"
              << "        km   primary satellite\n";
    for (const auto& station : stations) {
        print_station(station);
        for (const auto& place : station.at("places"))
            std::cout << "   " << std::setprecision(COORDINATE_DIGITS)
                      << place.at("latitude_deg").get<double>() << " "
                      << place.at("longitude_deg").get<double>() << " "
                      << place.at("ut").get<std::string>();
        std::cout << "\n";
    }
}

void print_sites(const json& sites) {
    if (sites.empty()) return;
    std::cout << "fixed sites\n";
    for (const auto& site : sites) {
        print_station(site);
        std::cout << "   " << std::left << std::setw(NAME_WIDTH)
                  << site.at("name").get<std::string>() << std::right
                  << site.at("ut").get<std::string>() << " UT, star at "
                  << std::setprecision(DISTANCE_DIGITS)
                  << site.at("star_altitude_deg").get<double>() << " deg\n";
    }
}

json coverage_json(const Result& result) {
    json coverage = json::array();
    for (const auto& [count, probability] : result.by_count)
        coverage.push_back(
            {{"stations", count}, {"goal_probability", probability}});
    return coverage;
}

}  // namespace

std::string clock_ut(const BesselianElements& elements, double hours) {
    const double days = elements.reference.mjd() + hours / HOURS_PER_DAY;
    const int seconds = static_cast<int>(std::lround((days - std::floor(days)) *
                                                     SECONDS_PER_DAY)) %
                        SECONDS_PER_DAY;
    std::ostringstream text;
    text << std::setfill('0') << std::setw(2) << seconds / SECONDS_PER_HOUR
         << ":" << std::setw(2)
         << seconds % SECONDS_PER_HOUR / SECONDS_PER_MINUTE << ":"
         << std::setw(2) << seconds % SECONDS_PER_MINUTE;
    return text.str();
}

json report_json(const Report& report) {
    const auto& options = report.problem.options;
    const auto& primary = report.problem.primary;
    return {{"goal",
             {{"primary_chords", options.goal.primary},
              {"satellite_chords", options.goal.satellite}}},
            {"primary",
             {{"diameter_km", primary.diameter_km},
              {"diameter_sigma_km", primary.diameter_sigma_km},
              {"path_sigma_km", primary.offset_sigma_km}}},
            {"clear_probability", options.success_probability},
            {"minimum_separation_km", options.minimum_separation_km},
            {"goal_probability", report.result.goal_probability},
            {"sites_alone_probability", report.result.sites_alone_probability},
            {"by_station_count", coverage_json(report.result)},
            {"mobile_stations", mobile_json(report)},
            {"fixed_sites", sites_json(report)}};
}

void print_report(const Report& report) {
    print_goal(report);
    print_mobile(mobile_json(report));
    print_sites(sites_json(report));
}

}  // namespace station_planner
