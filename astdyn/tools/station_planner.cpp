/**
 * @file station_planner.cpp
 * @brief Where to put observing stations for one occultation found by
 *        ioccultcalc, so that the wanted chords are most likely.
 *
 * Inputs: the event (JSON of ioccultcalc), the path uncertainty, the size of
 * the asteroid and of its satellite if any, the sites already decided and the
 * number of mobile stations. See docs/STATION_PLANNER.md.
 *
 * Usage:
 *   station_planner --events events.json --stations 6 --goal-primary 3 \
 *                   --clear-probability 0.7 --longitudes -117.0
 */
#include <boost/program_options.hpp>
#include <fstream>
#include <iostream>

#include "station_planner_parts.hpp"

namespace po = boost::program_options;
using namespace station_planner;

namespace {

template <typename Value>
auto defaulted(Value& target) {
    return po::value(&target)->default_value(target);
}

void add_file_options(po::options_description& desc, Arguments& a) {
    desc.add_options()("help", "show this help")(
        "events", po::value(&a.files.events)->required(),
        "ioccultcalc JSON output")("event-index", defaulted(a.event_index),
                                   "event in the JSON file")(
        "sites", po::value(&a.files.sites),
        "CSV of the fixed sites: "
        "name,latitude,longitude[,height_m[,clear_probability]]")(
        "json-output", po::value(&a.files.json_output),
        "write the result as JSON")("kml-output",
                                    po::value(&a.files.kml_output),
                                    "write the lines of the stations as KML");
}

void add_primary_options(po::options_description& desc, BodyKnowledge& body) {
    desc.add_options()("diameter-km", po::value(&body.diameter_km),
                       "diameter of the asteroid; default: the event's")(
        "diameter-sigma-km", defaulted(body.diameter_sigma_km),
        "its 1-sigma uncertainty")(
        "primary-sigma-km", po::value(&body.offset_sigma_km),
        "1-sigma cross-track uncertainty of the path; default: the event's")(
        "primary-offset-km", defaulted(body.offset_km),
        "expected shift of the primary from the predicted central line");
}

void add_satellite_options(po::options_description& desc, Arguments& a) {
    BodyKnowledge& body = a.satellite;
    desc.add_options()("satellite-diameter-km", defaulted(body.diameter_km),
                       "diameter of the satellite; 0 = no satellite")(
        "satellite-diameter-sigma-km", defaulted(body.diameter_sigma_km),
        "its 1-sigma uncertainty")(
        "satellite-offset-km", defaulted(body.offset_km),
        "satellite from the primary, across the track")(
        "satellite-sigma-km", defaulted(body.offset_sigma_km),
        "1-sigma uncertainty of that offset")(
        "satellite-models", po::value(&a.files.satellite_models),
        "Gaia DR4 models of the satellite (CSV), when its orbit is unknown");
}

void add_plan_options(po::options_description& desc, Arguments& a) {
    a.plan.mobile_count = DEFAULT_STATION_COUNT;
    a.plan.minimum_separation_km = 0.0;
    a.scenarios.minimum_chord_km = DEFAULT_MINIMUM_CHORD_KM;
    desc.add_options()("stations", defaulted(a.plan.mobile_count),
                       "mobile stations to place")(
        "goal-primary", defaulted(a.plan.goal.primary),
        "chords wanted on the asteroid")(
        "goal-satellite", defaulted(a.plan.goal.satellite),
        "chords wanted on the satellite, together with the others")(
        "clear-probability", defaulted(a.plan.success_probability),
        "probability that a station works under a clear sky")(
        "min-separation-km", defaulted(a.plan.minimum_separation_km),
        "smallest distance between stations; 0 = a tenth of the smallest "
        "body")("min-chord-km", defaulted(a.scenarios.minimum_chord_km),
                "shortest chord that can be timed");
}

void add_report_options(po::options_description& desc, Arguments& a) {
    desc.add_options()("longitudes",
                       po::value(&a.ground.longitudes_deg)->multitoken(),
                       "print where each line crosses these longitudes [deg]")(
        "ground-height-m", defaulted(a.ground.height_m),
        "height of the ground for the lines [m]")(
        "samples", defaulted(a.scenarios.scenario_count), "random scenarios")(
        "seed", defaulted(a.scenarios.seed), "random seed");
}

po::options_description option_list(Arguments& a) {
    po::options_description desc("station_planner options");
    add_file_options(desc, a);
    add_primary_options(desc, a.primary);
    add_satellite_options(desc, a);
    add_plan_options(desc, a);
    add_report_options(desc, a);
    return desc;
}

/// Plans, prints and writes the requested files.
void report_plan(const Arguments& arguments) {
    const json event = read_event(arguments);
    const BesselianElements elements = elements_of(event);
    const ShadowTrack track(elements);
    const Problem problem = problem_of(arguments, event, track);
    const Result result = solve(problem);
    const Report report{arguments, problem, result, track, elements};
    print_report(report);
    if (!arguments.files.json_output.empty())
        std::ofstream(arguments.files.json_output)
            << report_json(report).dump(JSON_INDENT) << "\n";
    if (!arguments.files.kml_output.empty())
        write_kml(report, arguments.files.kml_output);
}

}  // namespace

int main(int argc, char** argv) {
    Arguments arguments;
    const auto desc = option_list(arguments);
    try {
        // Negative longitudes are values, not options: no short options.
        const int style = po::command_line_style::unix_style &
                          ~po::command_line_style::allow_short;
        po::variables_map vm;
        po::store(po::parse_command_line(argc, argv, desc, style), vm);
        if (vm.count("help")) {
            std::cout << desc << "\n";
            return 0;
        }
        po::notify(vm);
        report_plan(arguments);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "station_planner: " << e.what() << "\n";
        return 1;
    }
}
