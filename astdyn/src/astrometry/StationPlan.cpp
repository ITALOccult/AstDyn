/**
 * @file StationPlan.cpp
 * @brief Placement of the mobile stations by greedy start and exchange.
 */
#include "astdyn/astrometry/StationPlan.hpp"
#include "ChordCountTable.hpp"
#include "StationSearch.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace astdyn::astrometry::stations {

namespace {

/// A condition on the options and what is wrong when it does not hold.
struct Requirement {
    const char* problem;
    bool is_satisfied;
};

void require(const Requirement& requirement) {
    if (!requirement.is_satisfied)
        throw std::invalid_argument(std::string("station plan: ") +
                                    requirement.problem);
}

void validate(const PlanOptions& options) {
    const ChordGoal& goal = options.goal;
    require({"the goal needs at least one chord",
             std::min(goal.primary, goal.satellite) >= 0 &&
                 goal.primary + goal.satellite > 0});
    require({"the number of stations is negative", options.mobile_count >= 0});
    require({"the separation must be positive",
             options.minimum_separation_km > 0.0});
    require({"the success probability must be in (0, 1]",
             options.success_probability > 0.0 &&
                 options.success_probability <= 1.0});
}

/** @brief The stations placed so far and the value of a plan. */
class StationPlanState {
public:
    /// @p scenarios must outlive the builder.
    StationPlanState(const std::vector<Scenario>& scenarios,
                     const std::vector<Station>& fixed,
                     const PlanOptions& options)
        : scenarios_(scenarios),
          search_(scenarios, options),
          options_(options),
          stations_(fixed),
          fixed_count_(fixed.size()) {}

    [[nodiscard]] std::vector<Station> mobile_stations() const {
        std::vector<Station> mobile(first_mobile(), stations_.end());
        std::sort(mobile.begin(), mobile.end(),
                  [](const Station& l, const Station& r) {
                      return l.cross_track_km < r.cross_track_km;
                  });
        return mobile;
    }

protected:
    [[nodiscard]] std::vector<Station>::const_iterator first_mobile() const {
        return stations_.begin() + static_cast<std::ptrdiff_t>(fixed_count_);
    }

    /// The stations after a common shift of the mobile ones; unchanged when
    /// one of them would come too close to a fixed station.
    [[nodiscard]] std::vector<Station> shifted_by(double shift_km) const {
        const std::vector<Station> fixed(stations_.begin(), first_mobile());
        auto shifted = fixed;
        for (auto it = first_mobile(); it != stations_.end(); ++it) {
            const double offset_km = it->cross_track_km + shift_km;
            if (!is_clear_of(fixed, offset_km, options_.minimum_separation_km))
                return stations_;
            shifted.push_back({offset_km, it->success_probability});
        }
        return shifted;
    }

    [[nodiscard]] double probability_of(
        const std::vector<Station>& stations) const {
        return goal_probability(scenarios_, stations, options_.goal);
    }

    [[nodiscard]] bool is_same_plan(const std::vector<Station>& other) const {
        return std::equal(stations_.begin(), stations_.end(), other.begin(),
                          other.end(), [](const auto& l, const auto& r) {
                              return l.cross_track_km == r.cross_track_km;
                          });
    }

    const std::vector<Scenario>& scenarios_;
    StationSearch search_;
    PlanOptions options_;
    std::vector<Station> stations_;
    std::size_t fixed_count_;
};

/// The plan under construction: the fixed stations, then the mobile ones.
class PlanBuilder : public StationPlanState {
public:
    using StationPlanState::StationPlanState;

    /// Adds the mobile stations one by one, each where it helps most.
    void place_greedily() {
        for (int i = 0; i < options_.mobile_count; ++i) {
            const auto offset_km = search_.best_offset_km(stations_);
            if (!offset_km) return;
            stations_.push_back({*offset_km, options_.success_probability});
        }
    }

    /// Moves one station at a time to its best place, then all of them
    /// together, until nothing moves. Stations held at the minimum separation
    /// block one another: only the common shift can move them.
    void exchange_until_stable() {
        for (int round = 0; round < MAX_EXCHANGE_ROUNDS; ++round) {
            const auto before = stations_;
            for (std::size_t i = fixed_count_; i < stations_.size(); ++i)
                replace_first_mobile();
            shift_together();
            if (is_same_plan(before)) return;
        }
    }

private:
    /// Takes the first mobile station out and puts it back, last, at its best
    /// place: called once per station, it goes round all of them.
    void replace_first_mobile() {
        const Station removed = *first_mobile();
        stations_.erase(first_mobile());
        const auto offset_km = search_.best_offset_km(stations_);
        stations_.push_back({offset_km.value_or(removed.cross_track_km),
                             removed.success_probability});
    }

    /// Moves all the mobile stations by the common shift that helps most.
    void shift_together() {
        const double step_km =
            options_.minimum_separation_km / POSITIONS_PER_SEPARATION;
        auto best = stations_;
        double best_probability = probability_of(stations_);
        for (int i = -MAX_SHIFT_STEPS; i <= MAX_SHIFT_STEPS; ++i) {
            const auto shifted = shifted_by(i * step_km);
            const double probability = probability_of(shifted);
            if (probability <= best_probability + MINIMUM_GAIN) continue;
            best_probability = probability;
            best = shifted;
        }
        stations_ = best;
    }
};

}  // namespace

double goal_probability(const std::vector<Scenario>& scenarios,
                        const std::vector<Station>& stations,
                        const ChordGoal& goal) {
    if (scenarios.empty()) return 0.0;
    double total = 0.0;
    for (const auto& table : chord_tables(scenarios, stations, goal))
        total += table.goal_probability();
    return total / static_cast<double>(scenarios.size());
}

StationPlan plan_stations(const std::vector<Scenario>& scenarios,
                          const std::vector<Station>& fixed,
                          const PlanOptions& options) {
    validate(options);
    PlanBuilder builder(scenarios, fixed, options);
    builder.place_greedily();
    builder.exchange_until_stable();
    StationPlan plan;
    plan.mobile = builder.mobile_stations();
    std::vector<Station> all = fixed;
    all.insert(all.end(), plan.mobile.begin(), plan.mobile.end());
    plan.goal_probability = goal_probability(scenarios, all, options.goal);
    return plan;
}

}  // namespace astdyn::astrometry::stations
