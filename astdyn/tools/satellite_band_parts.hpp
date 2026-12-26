#pragma once
/// The pieces of satellite_band: event reading and band computation.

#include <nlohmann/json.hpp>
#include <string>
#include <utility>
#include <vector>

#include "astdyn/astrometry/SatelliteSearchRegion.hpp"
#include "satellite_band_constants.hpp"

namespace satellite_band {

using nlohmann::json;
using namespace astdyn::astrometry::satellite;

/// Files read and written.
struct FileArguments {
    std::string models_path, events_path, json_output, samples_output;
};

/// The parsed command line.
struct Arguments : FileArguments {
    int event_index = 0, station_count = DEFAULT_STATION_COUNT;
    double radius_km = 0.0, minimum_chord_km = DEFAULT_MINIMUM_CHORD_KM;
    RegionOptions region;
};

/// The event chosen with --event-index in ioccultcalc's JSON output.
json read_event(const Arguments& arguments);
/// Star direction, shadow velocity and primary radius of the event.
EventGeometry event_geometry(const json& event, double radius_km);
/// Shadow speed on the fundamental plane [km/s].
double shadow_speed_km_s(const json& event);
/// --radius-km, else half the event's diameter.
double primary_radius_km(const Arguments& arguments, const json& event);
/// --primary-sigma-km, else the event's path error in km.
double primary_sigma_km(const Arguments& arguments, const json& event);
/// Asteroid number of the event; 0 when it has none.
long long asteroid_number(const json& event);
/// DR4 satellite models of the event's asteroid.
std::vector<SatelliteModel> models_of(const Arguments& arguments,
                                      const json& event);

/// The band for one set of samples: all of them, or one DR4 size solution.
struct Band {
    std::string label;
    double share = 1.0;  ///< fraction of all samples
    RegionSummary summary;
    double chord_width_km = 0.0;
    double satellite_duration_s = 0.0;  ///< central chord of the satellite
    std::vector<StationSlot> stations;
    std::vector<std::pair<int, double>>
        coverage_curve;  ///< stations -> probability covered
};

/// What every band of one run shares.
struct BandContext {
    double total_samples;
    const Arguments& arguments;
    double speed_km_s;
};

/// The band of all samples, then one per DR4 size solution.
std::vector<Band> bands_of(const std::vector<OffsetSample>& samples,
                           const Arguments& arguments, double speed_km_s);
/// The band as JSON.
json band_json(const Band& band);
/// The band as text on standard output.
void print_band(const Band& band);
/// The samples as CSV.
void write_samples(const std::string& path,
                   const std::vector<OffsetSample>& samples);

}  // namespace satellite_band
