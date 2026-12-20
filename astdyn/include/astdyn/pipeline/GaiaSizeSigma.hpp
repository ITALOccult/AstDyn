#pragma once
/**
 * @file GaiaSizeSigma.hpp
 * @brief Gaia FPR sigmas widened by a fraction of the apparent diameter.
 */
#include <vector>

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/pipeline/Orbit.hpp"

namespace astdyn::pipeline {

/**
 * @brief Adds in quadrature, to each Gaia FPR observation of @p all,
 *        config.fit_gaia_fpr_size_factor times the apparent diameter of the
 *        asteroid at its epoch (config.fit_target_diameter_km, distance from
 *        the geocentre along @p orbit); nothing when either is zero.
 * @return how many observations were widened.
 */
std::size_t widen_gaia_for_size(
    std::vector<observations::OpticalObservation>& all,
    const LoadedOrbit& orbit, const AstDynConfig& config);

}  // namespace astdyn::pipeline
