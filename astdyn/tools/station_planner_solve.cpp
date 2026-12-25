/// Placement of the stations and measure of the plan.

#include "station_planner_parts.hpp"

namespace station_planner {

namespace {

std::vector<Scenario> scenarios_of(const Problem& problem,
                                   const ScenarioOptions& options) {
    std::vector<SatelliteDraw> draws = problem.gaia_satellite;
    if (problem.satellite) draws = draw_satellite(*problem.satellite, options);
    return draw_scenarios(problem.primary, draws, options);
}

std::vector<Scenario> check_scenarios(const Problem& problem) {
    ScenarioOptions options = problem.scenarios;
    options.scenario_count *= CHECK_SCENARIO_FACTOR;
    options.seed += CHECK_SEED_SHIFT;
    return scenarios_of(problem, options);
}

std::vector<Station> site_stations(const Problem& problem) {
    std::vector<Station> stations;
    for (const auto& fixed : problem.sites) {
        // Below the horizon the site exists but records nothing.
        const bool is_up = fixed.pass.star_altitude_deg > 0.0;
        stations.push_back(
            {fixed.pass.cross_track_km, is_up ? fixed.clear_probability : 0.0});
    }
    return stations;
}

std::vector<StationOdds> odds_of(const std::vector<Scenario>& scenarios,
                                 const std::vector<Station>& stations) {
    std::vector<StationOdds> odds;
    for (const auto& station : stations) {
        const std::vector<Station> alone{{station.cross_track_km, 1.0}};
        odds.push_back({goal_probability(scenarios, alone, {1, 0}),
                        goal_probability(scenarios, alone, {0, 1})});
    }
    return odds;
}

double probability_with(const std::vector<Scenario>& scenarios,
                        std::vector<Station> stations, const StationPlan& plan,
                        const ChordGoal& goal) {
    stations.insert(stations.end(), plan.mobile.begin(), plan.mobile.end());
    return goal_probability(scenarios, stations, goal);
}

static PlanOptions with_mobile_count(PlanOptions options, int count) {
    options.mobile_count = count;
    return options;
}

}  // namespace

Result solve(const Problem& problem) {
    const auto planning = scenarios_of(problem, problem.scenarios);
    const auto check = check_scenarios(problem);
    const auto sites = site_stations(problem);
    const auto plan = plan_stations(planning, sites, problem.options);
    Result result;
    result.mobile = plan.mobile;
    result.mobile_odds = odds_of(check, plan.mobile);
    result.site_odds = odds_of(check, sites);
    result.goal_probability =
        probability_with(check, sites, plan, problem.options.goal);
    result.sites_alone_probability =
        goal_probability(check, sites, problem.options.goal);
    for (const int count : TRIED_COUNTS)
        result.by_count.emplace_back(
            count, probability_with(
                       check, sites,
                       plan_stations(planning, sites,
                                     with_mobile_count(problem.options, count)),
                       problem.options.goal));
    return result;
}

}  // namespace station_planner
