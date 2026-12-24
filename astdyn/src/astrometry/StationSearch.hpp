#ifndef ASTDYN_SRC_ASTROMETRY_STATION_SEARCH_HPP
#define ASTDYN_SRC_ASTROMETRY_STATION_SEARCH_HPP

/**
 * @file StationSearch.hpp
 * @brief Best place for one more station (internal to StationPlan).
 */

#include "ChordCountTable.hpp"
#include "astdyn/astrometry/StationPlan.hpp"

#include <optional>
#include <vector>

namespace astdyn::astrometry::stations {

/// Equally spaced candidate offsets across the track.
struct OffsetGrid {
    double first_km = 0.0;
    double step_km = 1.0;
    std::size_t count = 0;

    [[nodiscard]] double offset_km(std::size_t index) const {
        return first_km + static_cast<double>(index) * step_km;
    }
};

/// True when @p offset_km is at least @p separation_km from every station.
[[nodiscard]] bool is_clear_of(const std::vector<Station>& stations,
                               double offset_km, double separation_km);

/// The band that the bodies can reach, sampled finely enough for
/// @p minimum_separation_km.
[[nodiscard]] OffsetGrid candidate_offsets(
    const std::vector<Scenario>& scenarios, double minimum_separation_km);

/// Chord tables of every scenario for a set of stations.
[[nodiscard]] std::vector<ChordCountTable> chord_tables(
    const std::vector<Scenario>& scenarios,
    const std::vector<Station>& stations, const ChordGoal& goal);

/// Finds the candidate that adds most to a set of stations, among those far
/// enough from all of them; nothing when none is allowed or useful. The
/// scenarios must outlive the search.
class StationSearch {
public:
    StationSearch(const std::vector<Scenario>& scenarios,
                  const PlanOptions& options);

    [[nodiscard]] std::optional<double> best_offset_km(
        const std::vector<Station>& stations) const;

private:
    /// Gain of one more station at each candidate, given @p stations.
    [[nodiscard]] std::vector<double> gain_by_offset(
        const std::vector<Station>& stations) const;

    const std::vector<Scenario>& scenarios_;
    PlanOptions options_;
    OffsetGrid grid_;
};

}  // namespace astdyn::astrometry::stations

#endif  // ASTDYN_SRC_ASTROMETRY_STATION_SEARCH_HPP
