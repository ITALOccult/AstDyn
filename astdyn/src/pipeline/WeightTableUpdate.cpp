/**
 * @file WeightTableUpdate.cpp
 * @brief Residuals of one object counted in the station weight table.
 */
#include "astdyn/pipeline/WeightTableUpdate.hpp"

#include <algorithm>
#include <map>

#include "astdyn/observations/MPCReader.hpp"
#include "astdyn/observations/ObservingNight.hpp"

namespace astdyn::pipeline {

namespace {

using Observations = std::vector<observations::OpticalObservation>;

/// The observations of @p source not counted yet.
Observations uncounted_observations(
    const observations::StationWeightTable& table,
    const WeightTableSource& source) {
    const double after_mjd = std::max(table.last_counted_mjd(source.id),
                                      source.since_mjd_utc);
    auto all = observations::MPCReader::readFile(source.mpc_file);
    std::erase_if(all, [after_mjd](const auto& observation) {
        return observation.time.mjd() <=
               after_mjd + observations::STATION_TABLE_SAME_TIME_DAYS;
    });
    return all;
}

std::vector<orbit_determination::ObservationResidual> residuals_of(
    const Observations& observations, const LoadedOrbit& orbit,
    const AstDynConfig& config) {
    AstDynEngine engine;
    AstDynConfig quiet = config;
    quiet.verbose = false;
    engine.set_config(quiet);
    engine.set_initial_orbit(orbit.elements);
    for (const auto& observation : observations)
        engine.add_observation(observation);
    return engine.orbit_residuals();
}

/// The residuals of one station in one night, and the year they count in.
struct NightResiduals {
    int year = 0;
    std::vector<observations::ResidualArcsec> residuals;
};

/// Residuals grouped by station and local night, so that the table also
/// measures how much the errors of one night are shared.
std::map<observations::NightKey, NightResiduals> by_night(
    const std::vector<orbit_determination::ObservationResidual>& residuals) {
    std::map<observations::NightKey, NightResiduals> nights;
    for (const auto& r : residuals) {
        const double mjd_utc = r.time.mjd();
        auto& night = nights[observations::night_of(
            {r.observatory_code, mjd_utc},
            observations::NightClock::LOCAL_NIGHT)];
        if (night.residuals.empty())
            night.year = observations::year_of(mjd_utc);
        night.residuals.push_back(
            {r.residual_ra.to_arcsec(), r.residual_dec.to_arcsec()});
    }
    return nights;
}

static double latest_mjd(
    const std::vector<observations::OpticalObservation>& observations) {
    double latest = observations.front().time.mjd();
    for (const auto& o : observations) latest = std::max(latest, o.time.mjd());
    return latest;
}

}  // namespace

std::size_t add_to_weight_table(observations::StationWeightTable& table,
                                const WeightTableSource& source,
                                const LoadedOrbit& orbit,
                                const AstDynConfig& config) {
    const auto observations = uncounted_observations(table, source);
    if (observations.empty()) return 0;
    for (const auto& [key, night] :
         by_night(residuals_of(observations, orbit, config)))
        table.add_night(key.first, night.year, night.residuals);
    table.set_last_counted_mjd(source.id, latest_mjd(observations));
    return observations.size();
}

}  // namespace astdyn::pipeline
