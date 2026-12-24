#ifndef ASTDYN_SRC_ASTROMETRY_CHORD_COUNT_TABLE_HPP
#define ASTDYN_SRC_ASTROMETRY_CHORD_COUNT_TABLE_HPP

/**
 * @file ChordCountTable.hpp
 * @brief Joint distribution of the chords of the two bodies in one scenario
 *        (internal to StationPlan).
 */

#include "astdyn/astrometry/StationPlan.hpp"

#include <cstddef>
#include <vector>

namespace astdyn::astrometry::stations {

/// Chords one station adds with a clear sky: 0 or 1 of each body.
struct StationChords {
    int primary = 0;
    int satellite = 0;
};

/// What the station at @p cross_track_km records in @p scenario.
[[nodiscard]] StationChords chords_at(const Scenario& scenario,
                                      double cross_track_km);

/// Probability of every pair (chords of the primary, of the satellite), each
/// count capped at the goal: more chords than wanted are worth no more.
class ChordCountTable {
public:
    explicit ChordCountTable(const ChordGoal& goal);

    /// Adds one station that works with probability @p success_probability.
    void add_station(const StationChords& chords, double success_probability);

    /// Probability that the goal is reached.
    [[nodiscard]] double goal_probability() const;

    /// Expected gain in worth from one more station recording @p chords with
    /// certainty; the worth is the goal, plus a tie-breaking progress term.
    [[nodiscard]] double gain(const StationChords& chords) const;

private:
    /// Index of the state reached from @p state by adding @p chords.
    [[nodiscard]] std::size_t next_state(std::size_t state,
                                         const StationChords& chords) const;
    [[nodiscard]] double worth(std::size_t state) const;

    ChordGoal goal_;
    std::vector<double> probability_;  ///< by primary count, then satellite's
};

}  // namespace astdyn::astrometry::stations

#endif  // ASTDYN_SRC_ASTROMETRY_CHORD_COUNT_TABLE_HPP
