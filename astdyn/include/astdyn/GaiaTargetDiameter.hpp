#pragma once
/**
 * @file GaiaTargetDiameter.hpp
 * @brief The diameter that puts the computed Gaia places at the photocentre:
 *        one rule for the engine, the pipeline, the reports and the app.
 *
 * config.fit_target_diameter_km when given (--asteroid-info), else the
 * measured diameter of allnum.db for the asteroid of the Gaia observations.
 * Never an estimate from H: it is off by 30-45% (median), and the asteroids
 * above 20 km, where the shift matters, nearly all have a measurement.
 */

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/observations/Observation.hpp"

#include <vector>

namespace astdyn {

/// The diameter for the fit of @p observations with the choices of @p config.
[[nodiscard]] GaiaTargetDiameter gaia_target_diameter(
    const AstDynConfig& config,
    const std::vector<observations::OpticalObservation>& observations);

/// Radius [m] of the photocentre shift of the Gaia places; 0: no shift.
[[nodiscard]] double gaia_photocentre_radius_m(
    const AstDynConfig& config,
    const std::vector<observations::OpticalObservation>& observations);

}  // namespace astdyn
