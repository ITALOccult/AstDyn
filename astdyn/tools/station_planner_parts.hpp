#pragma once
/// The pieces of station_planner: inputs, planning and reports.

#include <nlohmann/json.hpp>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "astdyn/astrometry/ShadowTrack.hpp"
#include "astdyn/astrometry/StationPlan.hpp"
#include "station_planner_constants.hpp"

namespace station_planner {

using nlohmann::json;
using namespace astdyn::astrometry::stations;
using astdyn::astrometry::shadow_track::BesselianElements;
using astdyn::astrometry::shadow_track::ShadowTrack;
using astdyn::astrometry::shadow_track::Site;
using astdyn::astrometry::shadow_track::SitePass;

/// Files named on the command line.
struct Files {
    std::string events, sites, satellite_models, json_output, kml_output;
};

/// The ground lines wanted in the report.
struct GroundOptions {
    std::vector<double> longitudes_deg;
    double height_m = 0.0;
};

/// The parsed command line.
struct Arguments {
    Files files;
    int event_index = 0;
    BodyKnowledge primary{0.0, FROM_EVENT, FROM_EVENT, 0.0};
    BodyKnowledge satellite;
    PlanOptions plan;
    ScenarioOptions scenarios;
    GroundOptions ground;
};

/// A site that takes part wherever the best place is.
struct FixedSite {
    std::string name;
    Site site;
    double clear_probability = 1.0;
    SitePass pass;
};

/// Everything the planning needs, with the defaults resolved.
struct Problem {
    BodyKnowledge primary;
    std::optional<BodyKnowledge> satellite;
    std::vector<SatelliteDraw> gaia_satellite;  ///< from DR4 models, if given
    std::vector<FixedSite> sites;
    PlanOptions options;
    ScenarioOptions scenarios;
};

/// Probabilities of one station with a clear sky.
struct StationOdds {
    double primary = 0.0;
    double satellite = 0.0;
};

/// The plan and its probabilities, measured on scenarios of their own.
struct Result {
    std::vector<Station> mobile;
    std::vector<StationOdds> mobile_odds;
    std::vector<StationOdds> site_odds;
    double goal_probability = 0.0;
    double sites_alone_probability = 0.0;
    std::vector<std::pair<int, double>> by_count;  ///< stations, probability
};

/// The event chosen with --event-index in ioccultcalc's JSON output.
json read_event(const Arguments& arguments);
/// Besselian elements of the event.
BesselianElements elements_of(const json& event);
/// Sizes, uncertainties, sites and goal, with the event's values as defaults.
Problem problem_of(const Arguments& arguments, const json& event,
                   const ShadowTrack& track);

/// Places the stations and measures the plan.
Result solve(const Problem& problem);

/// What the reports describe.
struct Report {
    const Arguments& arguments;
    const Problem& problem;
    const Result& result;
    const ShadowTrack& track;
    BesselianElements elements;
};

/// UT as hh:mm:ss, @p hours after the reference of the elements.
std::string clock_ut(const BesselianElements& elements, double hours);
/// The report as text on standard output.
void print_report(const Report& report);
/// The report as JSON.
json report_json(const Report& report);
/// One line per station and per fixed site.
void write_kml(const Report& report, const std::string& path);

}  // namespace station_planner
