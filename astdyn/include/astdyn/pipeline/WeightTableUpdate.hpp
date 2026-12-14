/**
 * @file WeightTableUpdate.hpp
 * @brief Updates a station weight table with the residuals of one object.
 */
#pragma once

#include <cstddef>
#include <string>

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/observations/StationWeightTable.hpp"
#include "astdyn/pipeline/Orbit.hpp"

namespace astdyn::pipeline {

/// Where the observations of one object are, and from when to count them.
struct WeightTableSource {
    std::string id;
    std::string mpc_file;        ///< 80-column records
    double since_mjd_utc = 0.0;  ///< older observations are not counted
};

/**
 * @brief Counts in @p table the residuals, for @p orbit, of the observations
 *        of @p source made after the last ones already counted for it.
 *
 * The residuals are computed as the fit computes them (AstDynEngine), the
 * orbit stays as it is: it should be well determined, so that the residuals
 * measure the stations rather than the orbit.
 * @return number of observations whose residuals were computed
 */
std::size_t add_to_weight_table(observations::StationWeightTable& table,
                                const WeightTableSource& source,
                                const LoadedOrbit& orbit,
                                const AstDynConfig& config);

}  // namespace astdyn::pipeline
