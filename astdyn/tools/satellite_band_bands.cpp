/// The satellite bands of satellite_band: chords, coverage, JSON and text.

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>

#include "satellite_band_parts.hpp"

namespace satellite_band {

namespace {

double smallest_satellite_radius_km(const std::vector<OffsetSample>& samples) {
    return std::min_element(samples.begin(), samples.end(),
                            [](const OffsetSample& l, const OffsetSample& r) {
                                return l.satellite_radius_km <
                                       r.satellite_radius_km;
                            })
        ->satellite_radius_km;
}

/// Greedy placement is prefix-stable: the first k of 30 chords are the k
/// chords.
void place_stations(Band& band, const std::vector<OffsetSample>& samples,
                    int station_count) {
    const int most_stations =
        std::max(station_count, COVERAGE_STATION_COUNTS.back());
    auto all_slots =
        recommend_stations(samples, most_stations, band.chord_width_km);
    for (const int count : COVERAGE_STATION_COUNTS) {
        if (count <= static_cast<int>(all_slots.size()))
            band.coverage_curve.emplace_back(
                count, all_slots[count - 1].cumulative_probability);
    }
    all_slots.resize(std::min<std::size_t>(all_slots.size(), station_count));
    band.stations = std::move(all_slots);
}

Band band_of(const std::string& label, const std::vector<OffsetSample>& samples,
             const BandContext& context) {
    Band band;
    band.label = label;
    band.share = static_cast<double>(samples.size()) / context.total_samples;
    band.summary = summarize_region(samples);
    // The smallest satellite sets the chord spacing: with the two DR4 size
    // solutions split about 50/50 the median jumps between them, and chords
    // spaced for the large one leave ~9 km holes if the satellite is the small
    // one.
    const double smallest_radius_km = smallest_satellite_radius_km(samples);
    band.chord_width_km = effective_chord_width_km(
        smallest_radius_km, context.arguments.minimum_chord_km);
    band.satellite_duration_s = 2.0 * smallest_radius_km / context.speed_km_s;
    place_stations(band, samples, context.arguments.station_count);
    return band;
}

json stations_json(const Band& band) {
    json stations = json::array();
    for (const auto& slot : band.stations) {
        stations.push_back(
            {{"cross_track_km", slot.cross_track_km},
             {"probability", slot.probability},
             {"cumulative_probability", slot.cumulative_probability}});
    }
    return stations;
}

json coverage_json(const Band& band) {
    json coverage = json::array();
    for (const auto& [count, covered] : band.coverage_curve)
        coverage.push_back({{"stations", count}, {"probability", covered}});
    return coverage;
}

void print_summary(const Band& band) {
    const auto& s = band.summary;
    std::cout << std::fixed << std::setprecision(DISTANCE_DIGITS)
              << "== " << band.label << " (" << PERCENT * band.share
              << "% of the samples)\n"
              << "  across the track: 68% within +/-" << s.cross_track_68_km
              << " km, 95% within +/-" << s.cross_track_95_km << " km (max "
              << s.cross_track_max_km << " km)\n"
              << "  from the primary centre: 68% < " << s.radial_68_km
              << " km, 95% < " << s.radial_95_km << " km\n"
              << std::setprecision(RADIUS_DIGITS) << "  satellite radius "
              << s.satellite_radius_median_km
              << " km (median), central duration of the smallest "
              << band.satellite_duration_s << " s, useful band per chord "
              << band.chord_width_km
              << " km\n  chords (km from the central line, + = left of the "
                 "motion):\n";
}

void print_coverage(const Band& band) {
    std::cout << "  coverage by number of stations:";
    for (const auto& [count, covered] : band.coverage_curve)
        std::cout << "  " << count << " -> "
                  << std::setprecision(PROBABILITY_DIGITS) << covered;
    std::cout << std::setprecision(RADIUS_DIGITS) << "\n";
}

void print_stations(const Band& band) {
    for (const auto& slot : band.stations) {
        std::cout << "    " << std::setw(CHORD_COLUMN_WIDTH)
                  << slot.cross_track_km
                  << "   p = " << std::setprecision(PROBABILITY_DIGITS)
                  << slot.probability
                  << "   cumulative = " << slot.cumulative_probability << "\n"
                  << std::setprecision(RADIUS_DIGITS);
    }
}

}  // namespace

std::vector<Band> bands_of(const std::vector<OffsetSample>& samples,
                           const Arguments& arguments, double speed_km_s) {
    const BandContext context{static_cast<double>(samples.size()), arguments,
                              speed_km_s};
    std::vector<Band> bands{band_of("all samples", samples, context)};
    for (int interval = 1; interval <= DR4_SIZE_SOLUTIONS; ++interval) {
        const auto subset = samples_of_interval(samples, interval);
        const std::string label =
            "DR4 size solution " + std::to_string(interval);
        if (!subset.empty()) bands.push_back(band_of(label, subset, context));
    }
    return bands;
}

json band_json(const Band& band) {
    const auto& s = band.summary;
    return {{"label", band.label},
            {"share", band.share},
            {"cross_track_68_km", s.cross_track_68_km},
            {"cross_track_95_km", s.cross_track_95_km},
            {"cross_track_max_km", s.cross_track_max_km},
            {"radial_68_km", s.radial_68_km},
            {"radial_95_km", s.radial_95_km},
            {"satellite_radius_median_km", s.satellite_radius_median_km},
            {"satellite_duration_s", band.satellite_duration_s},
            {"chord_width_km", band.chord_width_km},
            {"stations", stations_json(band)},
            {"coverage_curve", coverage_json(band)}};
}

void print_band(const Band& band) {
    print_summary(band);
    print_coverage(band);
    print_stations(band);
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

}  // namespace satellite_band
