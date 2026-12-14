/**
 * @file WeightTableUpdate.cpp
 * @brief Residuals of one object counted in the station weight table.
 */
#include "astdyn/pipeline/WeightTableUpdate.hpp"

#include <algorithm>

#include "astdyn/observations/MPCReader.hpp"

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

}  // namespace

std::size_t add_to_weight_table(observations::StationWeightTable& table,
                                const WeightTableSource& source,
                                const LoadedOrbit& orbit,
                                const AstDynConfig& config) {
    const auto observations = uncounted_observations(table, source);
    if (observations.empty()) return 0;
    for (const auto& residual : residuals_of(observations, orbit, config))
        table.add_residual(residual.observatory_code,
                           observations::year_of(residual.time.mjd()),
                           residual.residual_ra.to_arcsec(),
                           residual.residual_dec.to_arcsec());
    const auto latest = std::ranges::max(
        observations, {}, [](const auto& o) { return o.time.mjd(); });
    table.set_last_counted_mjd(source.id, latest.time.mjd());
    return observations.size();
}

}  // namespace astdyn::pipeline
