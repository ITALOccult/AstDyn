/**
 * @file StationSearch.cpp
 * @brief Best place for one more station.
 */
#include "StationSearch.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <array>

namespace astdyn::astrometry::stations {

namespace {

/// Half-open range of candidate indices.
struct IndexRange {
    std::size_t first = 0;
    std::size_t last = 0;
};

std::size_t clamped_index(double position, std::size_t count) {
    return static_cast<std::size_t>(
        std::clamp(position, 0.0, static_cast<double>(count)));
}

/// Candidates strictly inside the strip, as chords_at() judges them.
IndexRange candidates_inside(const ChordStrip& strip, const OffsetGrid& grid) {
    if (strip.half_width_km <= 0.0) return {};
    const double centre = (strip.centre_km - grid.first_km) / grid.step_km;
    const double half_width = strip.half_width_km / grid.step_km;
    const std::size_t first =
        clamped_index(std::floor(centre - half_width) + 1.0, grid.count);
    const std::size_t last =
        clamped_index(std::ceil(centre + half_width), grid.count);
    return {first, std::max(first, last)};
}

IndexRange intersection(const IndexRange& a, const IndexRange& b) {
    const std::size_t first = std::max(a.first, b.first);
    return {first, std::max(first, std::min(a.last, b.last))};
}

/// Adds @p value over a range, on the differences of the final curve: the
/// cost does not depend on how many candidates the range holds.
void add_over(std::vector<double>& differences, const IndexRange& range,
              double value) {
    differences[range.first] += value;
    differences[range.last] -= value;
}

void add_edges_km(std::vector<double>& edges_km, const ChordStrip& strip) {
    if (strip.half_width_km <= 0.0) return;
    edges_km.push_back(strip.centre_km - strip.half_width_km);
    edges_km.push_back(strip.centre_km + strip.half_width_km);
}

std::vector<double> sorted_edges_km(const std::vector<Scenario>& scenarios) {
    std::vector<double> edges_km;
    for (const auto& scenario : scenarios) {
        add_edges_km(edges_km, scenario.primary);
        add_edges_km(edges_km, scenario.satellite);
    }
    std::sort(edges_km.begin(), edges_km.end());
    return edges_km;
}

/// Adds to @p differences the gain of a station at every offset that sees
/// the primary, the satellite or both in @p scenario.
void add_gains(std::vector<double>& differences, const Scenario& scenario,
               const ChordCountTable& table, const OffsetGrid& grid) {
    const auto primary = candidates_inside(scenario.primary, grid);
    const auto satellite = candidates_inside(scenario.satellite, grid);
    const std::array<double, 2> alone{table.gain({1, 0}), table.gain({0, 1})};
    add_over(differences, primary, alone[0]);
    add_over(differences, satellite, alone[1]);
    add_over(differences, intersection(primary, satellite),
             table.gain({1, 1}) - alone[0] - alone[1]);
}

}  // namespace

bool is_clear_of(const std::vector<Station>& stations, double offset_km,
                 double separation_km) {
    return std::none_of(stations.begin(), stations.end(), [&](const auto& s) {
        return std::abs(s.cross_track_km - offset_km) <
               separation_km - SEPARATION_SLACK_KM;
    });
}

OffsetGrid candidate_offsets(const std::vector<Scenario>& scenarios,
                             double minimum_separation_km) {
    const auto edges_km = sorted_edges_km(scenarios);
    if (edges_km.empty()) return {};
    const auto tail = static_cast<std::size_t>(
        BAND_TAIL * static_cast<double>(edges_km.size()));
    const double first_km = edges_km[tail];
    const double width_km = edges_km[edges_km.size() - 1 - tail] - first_km;
    const double step_km =
        std::max(minimum_separation_km / POSITIONS_PER_SEPARATION,
                 width_km / MAX_POSITIONS);
    return {first_km, step_km,
            static_cast<std::size_t>(width_km / step_km) + 1};
}

std::vector<ChordCountTable> chord_tables(
    const std::vector<Scenario>& scenarios,
    const std::vector<Station>& stations, const ChordGoal& goal) {
    std::vector<ChordCountTable> tables(scenarios.size(),
                                        ChordCountTable(goal));
    for (std::size_t i = 0; i < scenarios.size(); ++i) {
        for (const auto& station : stations)
            tables[i].add_station(
                chords_at(scenarios[i], station.cross_track_km),
                station.success_probability);
    }
    return tables;
}

StationSearch::StationSearch(const std::vector<Scenario>& scenarios,
                             const PlanOptions& options)
    : scenarios_(scenarios),
      options_(options),
      grid_(candidate_offsets(scenarios, options.minimum_separation_km)) {}

std::vector<double> StationSearch::gain_by_offset(
    const std::vector<Station>& stations) const {
    const auto tables = chord_tables(scenarios_, stations, options_.goal);
    std::vector<double> differences(grid_.count + 1, 0.0);
    for (std::size_t i = 0; i < tables.size(); ++i)
        add_gains(differences, scenarios_[i], tables[i], grid_);
    std::partial_sum(differences.begin(), differences.end(),
                     differences.begin());
    return differences;
}

std::optional<double> StationSearch::best_offset_km(
    const std::vector<Station>& stations) const {
    const auto gains = gain_by_offset(stations);
    std::optional<double> best_km;
    double best_gain = MINIMUM_GAIN;
    for (std::size_t i = 0; i < grid_.count; ++i) {
        if (gains[i] <= best_gain) continue;
        if (!is_clear_of(stations, grid_.offset_km(i),
                         options_.minimum_separation_km))
            continue;
        best_gain = gains[i];
        best_km = grid_.offset_km(i);
    }
    return best_km;
}

}  // namespace astdyn::astrometry::stations
