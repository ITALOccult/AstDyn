/**
 * @file test_station_plan.cpp
 * @brief Best observing stations: closed forms and exhaustive search.
 *
 * Every expected value is a closed form of the normal distribution, a full
 * enumeration of the clear and cloudy skies, or an exhaustive search over the
 * positions; none was read from the program's own output.
 */

#include <gtest/gtest.h>
#include <astdyn/astrometry/StationPlan.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

using namespace astdyn::astrometry::stations;

namespace {

constexpr double STATISTICAL_TOLERANCE = 0.015;

/// Probability of a normal variable within @p limit_sigma of its mean.
double within(double limit_sigma) { return std::erf(limit_sigma / std::sqrt(2.0)); }

std::vector<Scenario> primary_only(double sigma_km, double diameter_km, int count = 20000) {
    return draw_scenarios({0.0, sigma_km, diameter_km, 0.0}, {}, {count, 7, 0.0});
}

PlanOptions options_for(ChordGoal goal, int mobile_count, double clear, double separation_km) {
    return {goal, mobile_count, clear, separation_km};
}

/// Primary 20 km and satellite 8 km across, the satellite about 9 km south.
std::vector<Scenario> binary_scenarios(int count) {
    const ScenarioOptions options{count, 11, 0.0};
    return draw_scenarios({0.0, 4.0, 20.0, 1.0}, draw_satellite({-9.0, 3.0, 8.0, 1.0}, options),
                          options);
}

/// Goal probability by enumeration of every combination of clear skies.
double enumerated_probability(const std::vector<Scenario>& scenarios,
                              const std::vector<Station>& stations, const ChordGoal& goal) {
    double total = 0.0;
    for (const auto& scenario : scenarios) {
        for (unsigned skies = 0; skies < (1u << stations.size()); ++skies) {
            double probability = 1.0;
            int primary = 0, satellite = 0;
            for (std::size_t i = 0; i < stations.size(); ++i) {
                const bool is_clear = (skies >> i) & 1u;
                const double clear = stations[i].success_probability;
                probability *= is_clear ? clear : 1.0 - clear;
                if (!is_clear) continue;
                const double x = stations[i].cross_track_km;
                primary += std::abs(x - scenario.primary.centre_km) < scenario.primary.half_width_km;
                satellite +=
                    std::abs(x - scenario.satellite.centre_km) < scenario.satellite.half_width_km;
            }
            if (primary >= goal.primary && satellite >= goal.satellite) total += probability;
        }
    }
    return total / static_cast<double>(scenarios.size());
}

/// Best goal probability of three stations over a 1 km grid.
double exhaustive_best_of_three(const std::vector<Scenario>& scenarios, const PlanOptions& options) {
    double best = 0.0;
    const double p = options.success_probability;
    const double gap = options.minimum_separation_km;
    for (double a = -26.0; a <= 22.0; a += 1.0)
        for (double b = a + gap; b <= 22.0; b += 1.0)
            for (double c = b + gap; c <= 22.0; c += 1.0)
                best = std::max(best, goal_probability(scenarios, {{a, p}, {b, p}, {c, p}},
                                                       options.goal));
    return best;
}

}  // namespace

TEST(StationPlan, OneStationOnTheLineHasTheNormalProbability) {
    const auto scenarios = primary_only(10.0, 20.0);
    EXPECT_NEAR(goal_probability(scenarios, {{0.0, 1.0}}, {1, 0}), within(1.0),
                STATISTICAL_TOLERANCE);
    EXPECT_NEAR(goal_probability(scenarios, {{0.0, 0.5}}, {1, 0}), 0.5 * within(1.0),
                STATISTICAL_TOLERANCE);
}

TEST(StationPlan, OneMobileStationGoesToTheCentralLine) {
    const auto plan = plan_stations(primary_only(10.0, 20.0), {}, options_for({1, 0}, 1, 1.0, 1.0));
    ASSERT_EQ(plan.mobile.size(), 1u);
    EXPECT_NEAR(plan.mobile[0].cross_track_km, 0.0, 1.5);
}

/// With a wide uncertainty and one chord wanted, the best is a fence without
/// holes or overlaps: n stations a diameter apart cover n diameters.
TEST(StationPlan, WideUncertaintyGivesAFenceOneDiameterApart) {
    const double sigma_km = 30.0, diameter_km = 10.0;
    const auto plan = plan_stations(primary_only(sigma_km, diameter_km), {},
                                    options_for({1, 0}, 5, 1.0, 1.0));
    ASSERT_EQ(plan.mobile.size(), 5u);
    EXPECT_NEAR(plan.goal_probability, within(5 * diameter_km / 2 / sigma_km),
                STATISTICAL_TOLERANCE);
    for (std::size_t i = 1; i < plan.mobile.size(); ++i)
        EXPECT_NEAR(plan.mobile[i].cross_track_km - plan.mobile[i - 1].cross_track_km, diameter_km,
                    1.0);
}

TEST(StationPlan, ProbabilityMatchesTheEnumerationOfTheSkies) {
    const auto scenarios = binary_scenarios(500);
    const std::vector<Station> stations{{-14.0, 0.6}, {-8.0, 0.9}, {-3.0, 0.5}, {4.0, 0.7}, {9.0, 0.8}};
    for (const ChordGoal goal : {ChordGoal{1, 0}, ChordGoal{0, 1}, ChordGoal{1, 1}, ChordGoal{3, 0},
                                 ChordGoal{2, 1}, ChordGoal{2, 2}})
        EXPECT_NEAR(goal_probability(scenarios, stations, goal),
                    enumerated_probability(scenarios, stations, goal), 1e-12);
}

TEST(StationPlan, PlanIsCloseToTheExhaustiveBest) {
    const auto scenarios = binary_scenarios(400);
    for (const ChordGoal goal : {ChordGoal{1, 0}, ChordGoal{0, 1}, ChordGoal{1, 1}, ChordGoal{3, 0},
                                 ChordGoal{2, 1}, ChordGoal{1, 2}}) {
        const auto options = options_for(goal, 3, 0.7, 2.0);
        const auto plan = plan_stations(scenarios, {}, options);
        EXPECT_GE(plan.goal_probability, exhaustive_best_of_three(scenarios, options) - 0.01)
            << goal.primary << "+" << goal.satellite;
    }
}

/// Stations at the minimum separation block one another: moved one at a time
/// they stay where the greedy start left them.
TEST(StationPlan, NoCommonShiftImprovesThePlan) {
    const auto scenarios = binary_scenarios(4000);
    const auto options = options_for({3, 1}, 5, 0.7, 5.0);
    const auto plan = plan_stations(scenarios, {}, options);
    for (double shift_km = -5.0; shift_km <= 5.0; shift_km += 0.5) {
        auto shifted = plan.mobile;
        for (auto& station : shifted) station.cross_track_km += shift_km;
        EXPECT_LE(goal_probability(scenarios, shifted, options.goal),
                  plan.goal_probability + 0.002);
    }
}

TEST(StationPlan, MobileStationsAvoidTheFixedSite) {
    const auto scenarios = primary_only(3.0, 20.0);
    const auto plan =
        plan_stations(scenarios, {{0.0, 1.0}}, options_for({3, 0}, 4, 0.8, 4.0));
    std::vector<double> offsets_km{0.0};
    for (const auto& station : plan.mobile) offsets_km.push_back(station.cross_track_km);
    std::sort(offsets_km.begin(), offsets_km.end());
    ASSERT_EQ(offsets_km.size(), 5u);
    for (std::size_t i = 1; i < offsets_km.size(); ++i)
        EXPECT_GE(offsets_km[i] - offsets_km[i - 1], 4.0 - 1e-6);
}

TEST(StationPlan, SatelliteMovesWithThePrimary) {
    const ScenarioOptions options{2000, 3, 0.0};
    const auto scenarios = draw_scenarios({0.0, 5.0, 20.0, 0.0},
                                          draw_satellite({-8.0, 0.0, 6.0, 0.0}, options), options);
    for (const auto& scenario : scenarios)
        EXPECT_NEAR(scenario.satellite.centre_km - scenario.primary.centre_km, -8.0, 1e-12);
}

TEST(StationPlan, ImpossibleOptionsAreRefused) {
    const auto scenarios = primary_only(3.0, 20.0, 10);
    EXPECT_THROW((void)plan_stations(scenarios, {}, options_for({0, 0}, 1, 1.0, 1.0)),
                 std::invalid_argument);
    EXPECT_THROW((void)plan_stations(scenarios, {}, options_for({1, 0}, 1, 0.0, 1.0)),
                 std::invalid_argument);
    EXPECT_THROW((void)plan_stations(scenarios, {}, options_for({1, 0}, 1, 1.0, 0.0)),
                 std::invalid_argument);
}
