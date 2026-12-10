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
#include <boost/program_options.hpp>
#include <fstream>
#include <iostream>

#include "satellite_band_parts.hpp"

namespace po = boost::program_options;
using namespace satellite_band;

namespace {

void add_input_options(po::options_description& desc, Arguments& a) {
    desc.add_options()("help", "show this help")(
        "models", po::value(&a.models_path)->required(),
        "CSV of gaiadr4.astrometric_satellite_phys_model rows")(
        "events", po::value(&a.events_path)->required(),
        "ioccultcalc JSON output")("event-index",
                                   po::value(&a.event_index)->default_value(0),
                                   "event in the JSON file")(
        "radius-km", po::value(&a.radius_km),
        "primary radius [km]; default: half the event diameter")(
        "stations",
        po::value(&a.station_count)->default_value(DEFAULT_STATION_COUNT),
        "number of chords to place")(
        "min-chord-km",
        po::value(&a.minimum_chord_km)->default_value(DEFAULT_MINIMUM_CHORD_KM),
        "shortest detectable chord [km]");
}

void add_region_options(po::options_description& desc, RegionOptions& region) {
    const RegionOptions defaults{};
    desc.add_options()(
        "samples",
        po::value(&region.sample_count)->default_value(defaults.sample_count),
        "Monte Carlo samples")("isotropic-fraction",
                               po::value(&region.isotropic_fraction)
                                   ->default_value(defaults.isotropic_fraction),
                               "share of orbits off the equatorial plane")(
        "sigma-scale",
        po::value(&region.separation_sigma_scale)
            ->default_value(DEFAULT_SIGMA_SCALE),
        "widen the DR4 separation sigma (2 by default: see the Arecibo "
        "validation)")(
        "seed", po::value(&region.seed)->default_value(defaults.seed),
        "random seed")("primary-sigma-km",
                       po::value(&region.primary_path_sigma_km)
                           ->default_value(FROM_EVENT_SIGMA_KM),
                       "1-sigma cross-track uncertainty of the primary's path "
                       "[km]; default: from the event's errors");
}

po::options_description option_list(Arguments& a) {
    po::options_description desc("satellite_band options");
    add_input_options(desc, a);
    add_region_options(desc, a.region);
    desc.add_options()("json-output", po::value(&a.json_output),
                       "write the result as JSON")("samples-output",
                                                   po::value(&a.samples_output),
                                                   "write the samples as CSV");
    return desc;
}

/// The region options with the primary's path uncertainty resolved.
RegionOptions region_of(const Arguments& a, const json& event) {
    RegionOptions region = a.region;
    region.primary_path_sigma_km = primary_sigma_km(a, event);
    if (region.primary_path_sigma_km <= 0.0)
        std::cerr << "satellite_band: warning: no uncertainty for the "
                     "primary's path (run ioccultcalc "
                     "with an orbit covariance, or pass --primary-sigma-km); "
                     "the band ignores it\n";
    return region;
}

/// Prints the bands and writes the requested files; returns the exit code.
int report_satellite_band(const Arguments& a) {
    const json event = read_event(a);
    const double radius_km = primary_radius_km(a, event);
    const RegionOptions region = region_of(a, event);
    const auto samples = sample_satellite_offsets(
        models_of(a, event), event_geometry(event, radius_km), region);
    json out = {{"asteroid", asteroid_number(event)},
                {"primary_radius_km", radius_km},
                {"primary_sigma_km", region.primary_path_sigma_km},
                {"shadow_speed_km_s", shadow_speed_km_s(event)},
                {"bands", json::array()}};
    for (const auto& band : bands_of(samples, a, shadow_speed_km_s(event))) {
        print_band(band);
        out["bands"].push_back(band_json(band));
    }
    if (!a.json_output.empty())
        std::ofstream(a.json_output) << out.dump(JSON_INDENT);
    if (!a.samples_output.empty()) write_samples(a.samples_output, samples);
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    Arguments arguments;
    const auto desc = option_list(arguments);
    try {
        po::variables_map vm;
        po::store(po::parse_command_line(argc, argv, desc), vm);
        if (vm.count("help")) {
            std::cout << desc << "\n";
            return 0;
        }
        po::notify(vm);
        return report_satellite_band(arguments);
    } catch (const std::exception& e) {
        std::cerr << "satellite_band: " << e.what() << "\n";
        return 1;
    }
}
