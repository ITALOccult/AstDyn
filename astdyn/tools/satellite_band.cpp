/**
 * @file satellite_band.cpp
 * @brief Search band of the satellite of a Gaia DR4 binary candidate, for one
 *        occultation event found by ioccultcalc.
 *
 * Inputs: the rows of gaiadr4.astrometric_satellite_phys_model for the asteroid
 * (scarica_gaia_satelliti.py downloads them), the event from ioccultcalc's JSON
 * output, the primary radius. Output: how far across the track the satellite
 * can be (68% and 95%), and where to put N chords to cover it best.
 *
 * Usage:
 *   satellite_band --models 4337_gaia_dr4_satellite.csv --events events.json \
 *                  --event-index 0 --radius-km 9.873 --stations 10
 */
#include "astdyn/astrometry/SatelliteSearchRegion.hpp"
#include "astdyn/core/Constants.hpp"

#include <boost/program_options.hpp>
#include <nlohmann/json.hpp>

#include <fstream>
#include <iomanip>
#include <iostream>

namespace po = boost::program_options;
using nlohmann::json;
using namespace astdyn;
using namespace astdyn::astrometry::satellite;

namespace {

constexpr double HOURS_TO_DEG = 15.0;
/// Fresnel scale of a main-belt occultation, as quoted by Lallemand et al. 2026.
constexpr double DEFAULT_MINIMUM_CHORD_KM = 0.34;

struct Arguments {
    std::string models_path, events_path, json_output, samples_output;
    int event_index = 0, station_count = 10;
    double radius_km = 0.0, minimum_chord_km = DEFAULT_MINIMUM_CHORD_KM;
    RegionOptions region;
};

po::options_description option_list(Arguments& a) {
    po::options_description desc("satellite_band options");
    desc.add_options()
        ("help", "show this help")
        ("models", po::value(&a.models_path)->required(), "CSV of gaiadr4.astrometric_satellite_phys_model rows")
        ("events", po::value(&a.events_path)->required(), "ioccultcalc JSON output")
        ("event-index", po::value(&a.event_index)->default_value(0), "event in the JSON file")
        ("radius-km", po::value(&a.radius_km), "primary radius [km]; default: half the event diameter")
        ("stations", po::value(&a.station_count)->default_value(10), "number of chords to place")
        ("min-chord-km", po::value(&a.minimum_chord_km)->default_value(DEFAULT_MINIMUM_CHORD_KM), "shortest detectable chord [km]")
        ("samples", po::value(&a.region.sample_count)->default_value(200000), "Monte Carlo samples")
        ("isotropic-fraction", po::value(&a.region.isotropic_fraction)->default_value(0.25), "share of orbits off the equatorial plane")
        ("sigma-scale", po::value(&a.region.separation_sigma_scale)->default_value(1.0), "widen the DR4 separation sigma")
        ("seed", po::value(&a.region.seed)->default_value(20261206), "random seed")
        ("json-output", po::value(&a.json_output), "write the result as JSON")
        ("samples-output", po::value(&a.samples_output), "write the samples as CSV");
    return desc;
}

json read_event(const Arguments& a) {
    std::ifstream in(a.events_path);
    if (!in) throw std::runtime_error("cannot open " + a.events_path);
    const json root = json::parse(in);
    const auto& events = root.at("events");
    if (a.event_index < 0 || a.event_index >= static_cast<int>(events.size()))
        throw std::runtime_error("event index out of range");
    return events.at(static_cast<std::size_t>(a.event_index));
}

EventGeometry event_geometry(const json& event, double radius_km) {
    const double ra_rad = event.at("star").at("ra_h").get<double>() * HOURS_TO_DEG * constants::DEG_TO_RAD;
    const double dec_rad = event.at("star").at("dec_deg").get<double>() * constants::DEG_TO_RAD;
    EventGeometry geometry;
    geometry.star_direction_icrf = Eigen::Vector3d(std::cos(dec_rad) * std::cos(ra_rad),
                                                   std::cos(dec_rad) * std::sin(ra_rad), std::sin(dec_rad));
    geometry.shadow_velocity_xi_eta = Eigen::Vector2d(event.at("elements").at("dx").get<double>(),
                                                      event.at("elements").at("dy").get<double>());
    geometry.primary_radius_km = radius_km;
    return geometry;
}

double primary_radius_km(const Arguments& a, const json& event) {
    if (a.radius_km > 0.0) return a.radius_km;
    const double diameter_km = event.at("object").value("diameter_km", 0.0);
    if (diameter_km <= 0.0) throw std::runtime_error("no diameter in the event: pass --radius-km");
    return 0.5 * diameter_km;
}

std::vector<SatelliteModel> models_of(const Arguments& a, const json& event) {
    const long long number = event.at("object").value("number", 0LL);
    std::vector<SatelliteModel> selected;
    for (const auto& model : read_satellite_models_csv(a.models_path)) {
        if (number == 0 || model.number_mp == number) selected.push_back(model);
    }
    if (selected.empty()) throw std::runtime_error("no DR4 satellite model for this asteroid");
    return selected;
}

json result_json(const RegionSummary& s, const std::vector<StationSlot>& slots, double chord_km) {
    json out = {{"cross_track_68_km", s.cross_track_68_km}, {"cross_track_95_km", s.cross_track_95_km},
                {"cross_track_max_km", s.cross_track_max_km}, {"radial_68_km", s.radial_68_km},
                {"radial_95_km", s.radial_95_km}, {"satellite_radius_median_km", s.satellite_radius_median_km},
                {"chord_width_km", chord_km}, {"stations", json::array()}};
    for (const auto& slot : slots) {
        out["stations"].push_back({{"cross_track_km", slot.cross_track_km}, {"probability", slot.probability},
                                   {"cumulative_probability", slot.cumulative_probability}});
    }
    return out;
}

void print_report(const RegionSummary& s, const std::vector<StationSlot>& slots, double chord_km) {
    std::cout << std::fixed << std::setprecision(1)
              << "Satellite offset across the track: 68% within +/-" << s.cross_track_68_km
              << " km, 95% within +/-" << s.cross_track_95_km << " km (max " << s.cross_track_max_km << " km)\n"
              << "Distance from the primary centre: 68% < " << s.radial_68_km << " km, 95% < "
              << s.radial_95_km << " km\n" << std::setprecision(2)
              << "Satellite radius (median): " << s.satellite_radius_median_km
              << " km; detectable chord band per station: " << chord_km << " km\n"
              << "Recommended chords (offset from the central line, + = left of the motion):\n";
    for (const auto& slot : slots) {
        std::cout << "  " << std::setw(8) << slot.cross_track_km << " km   p = " << std::setprecision(3)
                  << slot.probability << "   cumulative = " << slot.cumulative_probability << "\n"
                  << std::setprecision(2);
    }
}

void write_samples(const std::string& path, const std::vector<OffsetSample>& samples) {
    std::ofstream out(path);
    out << "xi_km,eta_km,cross_track_km,satellite_radius_km\n";
    for (const auto& s : samples)
        out << s.xi_km << ',' << s.eta_km << ',' << s.cross_track_km << ',' << s.satellite_radius_km << '\n';
}

int run(const Arguments& a) {
    const json event = read_event(a);
    const double radius_km = primary_radius_km(a, event);
    const auto samples = sample_satellite_offsets(models_of(a, event), event_geometry(event, radius_km), a.region);
    const auto summary = summarize_region(samples);
    const double chord_km = effective_chord_width_km(summary.satellite_radius_median_km, a.minimum_chord_km);
    const auto slots = recommend_stations(samples, a.station_count, chord_km);
    print_report(summary, slots, chord_km);
    if (!a.json_output.empty()) std::ofstream(a.json_output) << result_json(summary, slots, chord_km).dump(2);
    if (!a.samples_output.empty()) write_samples(a.samples_output, samples);
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    Arguments arguments;
    const auto desc = option_list(arguments);
    try {
        po::variables_map vm;
        po::store(po::parse_command_line(argc, argv, desc), vm);
        if (vm.count("help")) { std::cout << desc << "\n"; return 0; }
        po::notify(vm);
        return run(arguments);
    } catch (const std::exception& e) {
        std::cerr << "satellite_band: " << e.what() << "\n";
        return 1;
    }
}
