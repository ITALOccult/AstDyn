/**
 * @file ObservationTreatment.hpp
 * @brief Sigmas and debiasing of the observations before the fit: AstDyS's
 *        station sigmas or JPL's (Veres et al. 2017), FCCT14 or JPL's
 *        catalogue debiasing (Eggl et al. 2020), TESS sector biases.
 */
#ifndef ASTDYN_ENGINE_OBSERVATION_TREATMENT_HPP
#define ASTDYN_ENGINE_OBSERVATION_TREATMENT_HPP

#include <vector>

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/observations/Observation.hpp"

namespace astdyn::observation_treatment {

/// True when the night model starts from station sigmas.
bool uses_station_sigmas(const AstDynConfig& config);

/// The observations with the station sigmas a night model starts from.
std::vector<observations::OpticalObservation> with_station_sigmas(
    std::vector<observations::OpticalObservation> observations,
    const AstDynConfig& config);

/// The observations debiased as JPL does, when its table is configured.
std::vector<observations::OpticalObservation> with_jpl_debiasing(
    std::vector<observations::OpticalObservation> observations,
    const AstDynConfig& config);

/// The observations without the bias of their TESS sector, when a table
/// of them is configured.
std::vector<observations::OpticalObservation> without_tess_sector_bias(
    std::vector<observations::OpticalObservation> observations,
    const AstDynConfig& config);

/// All of the above, in that order.
std::vector<observations::OpticalObservation> treated(
    std::vector<observations::OpticalObservation> observations,
    const AstDynConfig& config);

}  // namespace astdyn::observation_treatment

#endif  // ASTDYN_ENGINE_OBSERVATION_TREATMENT_HPP
