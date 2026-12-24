/**
 * @file ChordCountTable.cpp
 * @brief Joint distribution of the chords of the two bodies in one scenario.
 */
#include "ChordCountTable.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::astrometry::stations {

namespace {

int chords_of(const ChordStrip& strip, double cross_track_km) {
    return std::abs(cross_track_km - strip.centre_km) < strip.half_width_km ? 1
                                                                            : 0;
}

std::size_t state_count(const ChordGoal& goal) {
    return static_cast<std::size_t>((goal.primary + 1) * (goal.satellite + 1));
}

}  // namespace

StationChords chords_at(const Scenario& scenario, double cross_track_km) {
    return {chords_of(scenario.primary, cross_track_km),
            chords_of(scenario.satellite, cross_track_km)};
}

ChordCountTable::ChordCountTable(const ChordGoal& goal)
    : goal_(goal), probability_(state_count(goal), 0.0) {
    probability_.front() = 1.0;
}

std::size_t ChordCountTable::next_state(std::size_t state,
                                        const StationChords& chords) const {
    const int stride = goal_.satellite + 1;
    const int index = static_cast<int>(state);
    const int primary =
        std::min(index / stride + chords.primary, goal_.primary);
    const int satellite =
        std::min(index % stride + chords.satellite, goal_.satellite);
    return static_cast<std::size_t>(primary * stride + satellite);
}

void ChordCountTable::add_station(const StationChords& chords,
                                  double success_probability) {
    if (chords.primary + chords.satellite == 0) return;
    // From the last state down: a target never precedes its source, so no
    // probability is moved twice by the same station.
    for (std::size_t state = probability_.size(); state-- > 0;) {
        const double moved = success_probability * probability_[state];
        probability_[state] -= moved;
        probability_[next_state(state, chords)] += moved;
    }
}

double ChordCountTable::goal_probability() const { return probability_.back(); }

double ChordCountTable::worth(std::size_t state) const {
    const int stride = goal_.satellite + 1;
    const int index = static_cast<int>(state);
    const double progress =
        static_cast<double>(index / stride + index % stride) /
        static_cast<double>(goal_.primary + goal_.satellite);
    const double reached = state + 1 == probability_.size() ? 1.0 : 0.0;
    return reached + PROGRESS_WEIGHT * progress;
}

double ChordCountTable::gain(const StationChords& chords) const {
    double total = 0.0;
    for (std::size_t state = 0; state < probability_.size(); ++state)
        total += probability_[state] *
                 (worth(next_state(state, chords)) - worth(state));
    return total;
}

}  // namespace astdyn::astrometry::stations
