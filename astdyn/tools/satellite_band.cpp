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

#include <array>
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
constexpr double SECONDS_PER_HOUR = 3600.0;
/// Fresnel scale of a main-belt occultation, as quoted by Lallemand et al.
/// 2026.
constexpr double DEFAULT_MINIMUM_CHORD_KM = 0.34;
/// (4337) Arecibo: the published orbit sits 2.4 DR4 sigma from the DR4
/// separation; with the sigma doubled it falls inside the band's tail.
constexpr double DEFAULT_SIGMA_SCALE = 2.0;
/// Station counts for the coverage curve.
constexpr std::array<int, 4> COVERAGE_STATION_COUNTS{5, 10, 20, 30};
/// Negative: take the primary's path uncertainty from the event file.
constexpr double FROM_EVENT_SIGMA_KM = -1.0;

struct Arguments {
    std::string models_path, events_path, json_output, samples_output;
    int event_index = 0, station_count = 10;
    double radius_km = 0.0, minimum_chord_km = DEFAULT_MINIMUM_CHORD_KM;
    RegionOptions region;
};

po::options_description option_list(Arguments& a) {
    po::options_description desc("satellite_band options");
    desc.add_options()("help", "show this help")(
        "models", po::value(&a.models_path)->required(),
        "CSV of gaiadr4.astrometric_satellite_phys_model rows")(
        "events", po::value(&a.events_path)->required(),
        "ioccultcalc JSON output")("event-index",
                                   po::value(&a.event_index)->default_value(0),
                                   "event in the JSON file")(
        "radius-km", po::value(&a.radius_km),
        "primary radius [km]; default: half the event diameter")(
        "stations", po::value(&a.station_count)->default_value(10),
        "number of chords to place")(
        "min-chord-km",
        po::value(&a.minimum_chord_km)->default_value(DEFAULT_MINIMUM_CHORD_KM),
        "shortest detectable chord [km]")(
        "samples", po::value(&a.region.sample_count)->default_value(200000),
        "Monte Carlo samples")(
        "isotropic-fraction",
        po::value(&a.region.isotropic_fraction)->default_value(0.25),
        "share of orbits off the equatorial plane")(
        "sigma-scale",
        po::value(&a.region.separation_sigma_scale)
            ->default_value(DEFAULT_SIGMA_SCALE),
        "widen the DR4 separation sigma (2 by default: see the Arecibo "
        "validation)")(
        "seed", po::value(&a.region.seed)->default_value(20261206),
        "random seed")("primary-sigma-km",
                       po::value(&a.region.primary_path_sigma_km)
                           ->default_value(FROM_EVENT_SIGMA_KM),
                       "1-sigma cross-track uncertainty of the primary's path "
                       "[km]; default: from the event's errors")(
        "json-output", po::value(&a.json_output), "write the result as JSON")(
        "samples-output", po::value(&a.samples_output),
        "write the samples as CSV");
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

double primary_radius_km(const Arguments& a, const json& event) {
    if (a.radius_km > 0.0) return a.radius_km;
    const double diameter_km = event.at("object").value("diameter_km", 0.0);
    if (diameter_km <= 0.0)
        throw std::runtime_error("no diameter in the event: pass --radius-km");
    return 0.5 * diameter_km;
}

/// ioccultcalc writes the path error in path widths (errors.path_widths): times
/// the diameter it is the 1-sigma cross-track uncertainty. Zero when the run
/// had no orbit covariance.
double primary_sigma_km(const Arguments& a, const json& event) {
    if (a.region.primary_path_sigma_km >= 0.0)
        return a.region.primary_path_sigma_km;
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

std::vector<SatelliteModel> models_of(const Arguments& a, const json& event) {
    const long long number = asteroid_number(event);
    std::vector<SatelliteModel> selected;
    for (const auto& model : read_satellite_models_csv(a.models_path)) {
        if (number == 0 || model.number_mp == number) selected.push_back(model);
    }
    if (selected.empty())
        throw std::runtime_error("no DR4 satellite model for this asteroid");
    return selected;
}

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

Band band_of(const std::string& label, const std::vector<OffsetSample>& samples,
             double total, const Arguments& a, double speed_km_s) {
    Band band;
    band.label = label;
    band.share = static_cast<double>(samples.size()) / total;
    band.summary = summarize_region(samples);
    // The smallest satellite sets the chord spacing: with the two DR4 size
    // solutions split about 50/50 the median jumps between them, and chords
    // spaced for the large one leave ~9 km holes if the satellite is the small
    // one.
    const double smallest_radius_km =
        std::min_element(samples.begin(), samples.end(),
                         [](const OffsetSample& l, const OffsetSample& r) {
                             return l.satellite_radius_km <
                                    r.satellite_radius_km;
                         })
            ->satellite_radius_km;
    band.chord_width_km =
        effective_chord_width_km(smallest_radius_km, a.minimum_chord_km);
    band.satellite_duration_s = 2.0 * smallest_radius_km / speed_km_s;
    // Greedy placement is prefix-stable: the first k of 30 chords are the k
    // chords.
    const int most_stations =
        std::max(a.station_count, COVERAGE_STATION_COUNTS.back());
    auto all_slots =
        recommend_stations(samples, most_stations, band.chord_width_km);
    for (const int count : COVERAGE_STATION_COUNTS) {
        if (count <= static_cast<int>(all_slots.size()))
            band.coverage_curve.emplace_back(
                count, all_slots[count - 1].cumulative_probability);
    }
    all_slots.resize(std::min<std::size_t>(all_slots.size(), a.station_count));
    band.stations = std::move(all_slots);
    return band;
}

json band_json(const Band& b) {
    const auto& s = b.summary;
    json out = {{"label", b.label},
                {"share", b.share},
                {"cross_track_68_km", s.cross_track_68_km},
                {"cross_track_95_km", s.cross_track_95_km},
                {"cross_track_max_km", s.cross_track_max_km},
                {"radial_68_km", s.radial_68_km},
                {"radial_95_km", s.radial_95_km},
                {"satellite_radius_median_km", s.satellite_radius_median_km},
                {"satellite_duration_s", b.satellite_duration_s},
                {"chord_width_km", b.chord_width_km},
                {"stations", json::array()},
                {"coverage_curve", json::array()}};
    for (const auto& [count, covered] : b.coverage_curve)
        out["coverage_curve"].push_back(
            {{"stations", count}, {"probability", covered}});
    for (const auto& slot : b.stations) {
        out["stations"].push_back(
            {{"cross_track_km", slot.cross_track_km},
             {"probability", slot.probability},
             {"cumulative_probability", slot.cumulative_probability}});
    }
    return out;
}

void print_band(const Band& b) {
    const auto& s = b.summary;
    std::cout << std::fixed << std::setprecision(1) << "== " << b.label << " ("
              << 100.0 * b.share << "% of the samples)\n"
              << "  across the track: 68% within +/-" << s.cross_track_68_km
              << " km, 95% within +/-" << s.cross_track_95_km << " km (max "
              << s.cross_track_max_km << " km)\n"
              << "  from the primary centre: 68% < " << s.radial_68_km
              << " km, 95% < " << s.radial_95_km << " km\n"
              << std::setprecision(2) << "  satellite radius "
              << s.satellite_radius_median_km
              << " km (median), central duration of the smallest "
              << b.satellite_duration_s << " s, useful band per chord "
              << b.chord_width_km
              << " km\n  chords (km from the central line, + = left of the "
                 "motion):\n";
    std::cout << "  coverage by number of stations:";
    for (const auto& [count, covered] : b.coverage_curve)
        std::cout << "  " << count << " -> " << std::setprecision(3) << covered;
    std::cout << std::setprecision(2) << "\n";
    for (const auto& slot : b.stations) {
        std::cout << "    " << std::setw(8) << slot.cross_track_km
                  << "   p = " << std::setprecision(3) << slot.probability
                  << "   cumulative = " << slot.cumulative_probability << "\n"
                  << std::setprecision(2);
    }
}

void write_samples(const std::string& path,
                   const std::vector<OffsetSample>& samples) {
    std::ofstream out(path);
    out << "xi_km,eta_km,cross_track_km,satellite_radius_km,orbit_radius_km,"
           "interval\n";
    for (const auto& s : samples) {
        out << s.xi_km << ',' << s.eta_km << ',' << s.cross_track_km << ','
            << s.satellite_radius_km << ',' << s.orbit_radius_km << ','
            << s.interval_index << '\n';
    }
}

std::vector<Band> bands_of(const std::vector<OffsetSample>& samples,
                           const Arguments& a, double speed_km_s) {
    const double total = static_cast<double>(samples.size());
    std::vector<Band> bands{
        band_of("all samples", samples, total, a, speed_km_s)};
    for (int interval = 1; interval <= 2; ++interval) {
        const auto subset = samples_of_interval(samples, interval);
        const std::string label =
            "DR4 size solution " + std::to_string(interval);
        if (!subset.empty())
            bands.push_back(band_of(label, subset, total, a, speed_km_s));
    }
    return bands;
}

int run(const Arguments& a) {
    const json event = read_event(a);
    const double radius_km = primary_radius_km(a, event);
    RegionOptions region = a.region;
    region.primary_path_sigma_km = primary_sigma_km(a, event);
    if (region.primary_path_sigma_km <= 0.0)
        std::cerr << "satellite_band: warning: no uncertainty for the "
                     "primary's path (run ioccultcalc "
                     "with an orbit covariance, or pass --primary-sigma-km); "
                     "the band ignores it\n";
    const auto samples = sample_satellite_offsets(
        models_of(a, event), event_geometry(event, radius_km), region);
    const auto bands = bands_of(samples, a, shadow_speed_km_s(event));
    json out = {{"asteroid", asteroid_number(event)},
                {"primary_radius_km", radius_km},
                {"primary_sigma_km", region.primary_path_sigma_km},
                {"shadow_speed_km_s", shadow_speed_km_s(event)},
                {"bands", json::array()}};
    for (const auto& band : bands) {
        print_band(band);
        out["bands"].push_back(band_json(band));
    }
    if (!a.json_output.empty()) std::ofstream(a.json_output) << out.dump(2);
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
        return run(arguments);
    } catch (const std::exception& e) {
        std::cerr << "satellite_band: " << e.what() << "\n";
        return 1;
    }
}
