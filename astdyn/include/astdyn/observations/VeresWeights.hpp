/**
 * @file VeresWeights.hpp
 * @brief The a priori sigmas of JPL (Veres et al. 2017, Icarus 296, 139).
 *
 * AstDyS's sigmas (the .rwo ones) and JPL's differ station by station; with
 * JPL's own observations our tracks stay up to 67 km from JPL's on the
 * five cases of Hristo. These are JPL's: Tables 2-4 of the paper for the CCD
 * stations, Table 5 for the other techniques, 1.0" for the other CCD
 * observations with a star catalogue and 1.5" without one.
 */
#ifndef ASTDYN_OBSERVATIONS_VERES_WEIGHTS_HPP
#define ASTDYN_OBSERVATIONS_VERES_WEIGHTS_HPP

#include <string>
#include <vector>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations {

/// Sigma of @p obs in RA*cos(Dec) and Dec [arcsec], before the factor
/// sqrt(N/4) of the nights with more than four observations.
double veres2017_sigma_arcsec(const OpticalObservation& obs);

/// Gives every observation its sigma of Veres et al. (2017), but those its
/// source gives no weight.
/// @return the number of observations whose sigma changed
int apply_veres2017_sigmas(std::vector<OpticalObservation>& observations);

/// true for "veres2017", false for "astdys".
/// @throws std::invalid_argument for any other name.
bool is_veres2017_sigmas_named(const std::string& name);

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_VERES_WEIGHTS_HPP
