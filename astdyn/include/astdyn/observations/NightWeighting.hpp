/**
 * @file NightWeighting.hpp
 * @brief How the fit weighs the observations one station made in one night.
 */
#ifndef ASTDYN_OBSERVATIONS_NIGHT_WEIGHTING_HPP
#define ASTDYN_OBSERVATIONS_NIGHT_WEIGHTING_HPP

#include <string>
#include <vector>

#include "astdyn/observations/Observation.hpp"
#include "astdyn/observations/StationWeightTable.hpp"

namespace astdyn::observations {

/**
 * @brief Models of the errors shared by the observations of one night.
 *
 * Every model but VERES_ON_INPUT starts from station sigmas: the .rwo ones
 * have AstDyS's own night factor removed first (remove_astdys_night_factor).
 */
enum class NightWeightingModel {
    /// sqrt(N/4) for N > 4 per UTC day on the sigmas as read, .rwo night
    /// factor included (AstDyn up to 4.2): kept as the default so that
    /// results change only when chosen.
    VERES_ON_INPUT,
    /// JPL (Veres et al. 2017): sqrt(N/4) for N > 4 per local night.
    JPL,
    /// AstDyS: sqrt(N) per UTC day, every night worth one observation.
    ASTDYS,
    /// sqrt(1 + (N - 1) rho) per local night, rho of the station and year
    /// from the weight table: the night mean then carries the information
    /// it has when its N errors share the correlation rho.
    CORRELATED
};

/// The model named @p name (veres, jpl, astdys, correlated).
/// @throws std::invalid_argument for any other name.
NightWeightingModel night_weighting_model_named(const std::string& name);

/// A model and, for CORRELATED, the table with the measured correlations
/// (none: night_weighting::DEFAULT_CORRELATION for every station).
struct NightWeighting {
    NightWeightingModel model = NightWeightingModel::VERES_ON_INPUT;
    const StationWeightTable* correlations = nullptr;
    /// Scatter of the residuals of each station, below which no sigma may
    /// go (none: no floor).
    const StationWeightTable* floors = nullptr;
};

/**
 * @brief Raises each sigma to the scatter of its station in
 *        weighting.floors, then inflates it by its night's factor.
 *
 * The floor is there because, once AstDyS's night factor is removed, the
 * TESS points (C57) keep about 0.55 arcsec against a real scatter of 1-3:
 * the 3-sigma rejection then dropped 120-150 of them on (89776) and (33272)
 * and moved the orbit by 80-120 km.
 * @return number of observations whose sigma changed
 */
int apply_night_weighting(std::vector<OpticalObservation>& observations,
                          const NightWeighting& weighting);

/**
 * @brief Raises each sigma to the scatter of its station in @p floors,
 *        without any night factor: the start of the group weighting, which
 *        measures the error shared inside a night instead of assuming it.
 * @return number of observations whose sigma changed
 */
int raise_to_station_floors(std::vector<OpticalObservation>& observations,
                            const StationWeightTable& floors);

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_NIGHT_WEIGHTING_HPP
