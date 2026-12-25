/**
 * @file SatelliteStations.cpp
 * @brief Placement of observing stations across the satellite search region.
 */
#include "astdyn/astrometry/SatelliteSearchRegion.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace astdyn::astrometry::satellite {

namespace {

using KmInterval = std::pair<double, double>;

bool overlaps_any(const KmInterval& window,
                  const std::vector<KmInterval>& taken) {
    return std::any_of(taken.begin(), taken.end(), [&](const KmInterval& t) {
        return window.first < t.second && t.first < window.second;
    });
}

std::size_t count_inside(const std::vector<double>& sorted_km,
                         const KmInterval& window) {
    const auto first =
        std::lower_bound(sorted_km.begin(), sorted_km.end(), window.first);
    const auto last =
        std::upper_bound(sorted_km.begin(), sorted_km.end(), window.second);
    return static_cast<std::size_t>(std::distance(first, last));
}

/// Widest-coverage window of @p width_km over the still-uncovered sorted
/// offsets that does not overlap a chord already placed. Each sample is tried
/// as the window's left and right edge, so a window can sit flush against a
/// taken one.
std::pair<KmInterval, std::size_t> best_window(
    const std::vector<double>& sorted_km, double width_km,
    const std::vector<KmInterval>& taken) {
    std::pair<KmInterval, std::size_t> best{{0.0, 0.0}, 0};
    for (const double edge_km : sorted_km) {
        for (const KmInterval& window :
             {KmInterval{edge_km, edge_km + width_km},
              KmInterval{edge_km - width_km, edge_km}}) {
            if (overlaps_any(window, taken)) continue;
            const std::size_t count = count_inside(sorted_km, window);
            if (count > best.second) best = {window, count};
        }
    }
    return best;
}

void remove_covered(std::vector<double>& uncovered_km,
                    const KmInterval& window) {
    std::erase_if(uncovered_km, [&](double x) {
        return x >= window.first && x <= window.second;
    });
}

std::vector<double> sorted_cross_track_km(
    const std::vector<OffsetSample>& samples) {
    std::vector<double> cross_track_km;
    for (const auto& s : samples) cross_track_km.push_back(s.cross_track_km);
    std::sort(cross_track_km.begin(), cross_track_km.end());
    return cross_track_km;
}

/// The stations placed so far and the samples they leave uncovered.
struct CoverageState {
    std::vector<double> uncovered_km;  ///< sorted
    double total = 1.0;                ///< samples at the start
    double covered = 0.0;
    std::vector<KmInterval> taken;
    std::vector<StationSlot> slots;
};

/// Adds the station that covers most of the uncovered samples; false when
/// none covers any.
bool add_best_station(CoverageState& state, double chord_width_km) {
    const auto [window, count] =
        best_window(state.uncovered_km, chord_width_km, state.taken);
    if (count == 0) return false;
    state.covered += static_cast<double>(count);
    state.slots.push_back({(window.first + window.second) / 2.0,
                           static_cast<double>(count) / state.total,
                           state.covered / state.total});
    state.taken.push_back(window);
    remove_covered(state.uncovered_km, window);
    return true;
}

}  // namespace

double effective_chord_width_km(double satellite_radius_km,
                                double minimum_chord_km) {
    const double half_chord_km = minimum_chord_km / 2.0;
    if (half_chord_km >= satellite_radius_km) return 0.0;
    return 2.0 * std::sqrt(satellite_radius_km * satellite_radius_km -
                           half_chord_km * half_chord_km);
}

std::vector<StationSlot> recommend_stations(
    const std::vector<OffsetSample>& samples, int station_count,
    double chord_width_km) {
    CoverageState state;
    state.uncovered_km = sorted_cross_track_km(samples);
    state.total = static_cast<double>(std::max<std::size_t>(samples.size(), 1));
    for (int i = 0; i < station_count && !state.uncovered_km.empty() &&
                    chord_width_km > 0.0;
         ++i)
        if (!add_best_station(state, chord_width_km)) break;
    return state.slots;
}

}  // namespace astdyn::astrometry::satellite
