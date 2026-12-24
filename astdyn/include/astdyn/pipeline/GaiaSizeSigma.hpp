#pragma once
/**
 * @file GaiaSizeSigma.hpp
 * @brief What the size of the asteroid does to its Gaia FPR observations:
 *        sigmas widened by a fraction of the apparent diameter, photocentre.
 */
#include <string>
#include <vector>

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/pipeline/Orbit.hpp"

namespace astdyn::pipeline {

/// @p config with the diameter that the Gaia places of @p observations need
/// (gaia_target_diameter()).
[[nodiscard]] AstDynConfig with_target_diameter(
    AstDynConfig config,
    const std::vector<observations::OpticalObservation>& observations);

/**
 * @brief Adds in quadrature, to each Gaia FPR observation of @p all,
 *        config.fit_gaia_fpr_size_factor times the apparent diameter of the
 *        asteroid at its epoch (config.fit_target_diameter_km, distance from
 *        the geocentre along @p orbit); nothing when either is zero.
 * @return how many observations were widened; logged when any.
 */
std::size_t widen_gaia_for_size(
    std::vector<observations::OpticalObservation>& all,
    const LoadedOrbit& orbit, const AstDynConfig& config);

/// Logs the diameter that put the Gaia places of asteroid @p name at the
/// photocentre, or warns that none is measured and they were not moved.
void report_photocentre(const std::string& name,
                        const GaiaTargetDiameter& target,
                        const AstDynConfig& config);

/// Writes in @p used what the photocentre did in the fit.
void set_photocentre_used(astrometry::OrbitUsed& used,
                          const GaiaTargetDiameter& target,
                          const AstDynConfig& config);

}  // namespace astdyn::pipeline
