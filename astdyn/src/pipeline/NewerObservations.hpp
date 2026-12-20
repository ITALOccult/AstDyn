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

/// Appends to @p all the occultations of diffcorr.occultations for the
/// asteroid of @p rwo_file (its stem); none when the key is unset.
std::size_t add_occultations(
    const std::string& rwo_file, const AstDynConfig& config,
    std::vector<observations::OpticalObservation>& all);

}  // namespace astdyn::pipeline
