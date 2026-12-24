/**
 * @file GaiaTargetDiameter.cpp
 * @brief The diameter that puts the computed Gaia places at the photocentre.
 */
#include "astdyn/GaiaTargetDiameter.hpp"

#include "astdyn/core/Constants.hpp"
#include "astdyn/io/LocalAsteroidCatalog.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"

#include <algorithm>

namespace astdyn {

GaiaTargetDiameter gaia_target_diameter(
    const AstDynConfig& config,
    const std::vector<observations::OpticalObservation>& observations) {
    const bool has_size_term =
        config.fit_gaia_photocentre || config.fit_gaia_fpr_size_factor > 0.0;
    if (!has_size_term) return {};
    const auto gaia = std::ranges::find_if(
        observations, orbit_determination::is_gaia_astrometry);
    if (gaia == observations.end()) return {};
    if (config.fit_target_diameter_km > 0.0)
        return {true, false, config.fit_target_diameter_km};
    const double measured_km =
        io::measured_asteroid_diameter(gaia->object_designation).first;
    return {true, measured_km <= 0.0, measured_km};
}

double gaia_photocentre_radius_m(
    const AstDynConfig& config,
    const std::vector<observations::OpticalObservation>& observations) {
    if (!config.fit_gaia_photocentre) return 0.0;
    return gaia_target_diameter(config, observations).diameter_km / 2.0 *
           constants::METERS_PER_KM;
}

}  // namespace astdyn
