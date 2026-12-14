#pragma once
/// The MPC observations newer than the .rwo, weighted as configured.

#include <string>
#include <vector>

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/observations/Observation.hpp"

namespace astdyn::pipeline {

/// MPC observations of @p mpc_file made after the last one of @p rwo, with
/// the sigmas the configuration asks for (ADES reports, station table).
std::vector<observations::OpticalObservation> weighted_newer_observations(
    const std::string& mpc_file,
    const std::vector<observations::OpticalObservation>& rwo,
    const AstDynConfig& config);

}  // namespace astdyn::pipeline
