/**
 * @file GaiaSizeSigma.cpp
 * @brief Gaia FPR sigmas widened by a fraction of the apparent diameter.
 */
#include "astdyn/pipeline/GaiaSizeSigma.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <ranges>

#include "GaiaSizeSigmaConstants.hpp"
#include "astdyn/AstDynEngine.hpp"
#include "astdyn/GaiaTargetDiameter.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/observations/GaiaSSOConstants.hpp"

namespace astdyn::pipeline {
namespace {

using observations::OpticalObservation;
using States = std::vector<physics::CartesianStateTyped<core::GCRF>>;

bool is_gaia(const OpticalObservation& obs) {
    return obs.observatory_code == observations::GAIA_FPR_STATION;
}

/// Heliocentric states of @p orbit every DISTANCE_STEP_DAYS over the Gaia
/// epochs, and the engine whose ephemeris gives the Earth.
States states_over(AstDynEngine& engine, double first_mjd, double last_mjd) {
    return engine.compute_ephemeris(
        time::EpochTDB::from_mjd(first_mjd),
        time::EpochTDB::from_mjd(last_mjd + gaia_size::DISTANCE_STEP_DAYS),
        gaia_size::DISTANCE_STEP_DAYS);
}

/// Index of the state of @p states, one every DISTANCE_STEP_DAYS, nearest
/// to @p mjd.
std::size_t nearest_state_index(const States& states, double mjd) {
    const double first_mjd = states.front().epoch.mjd();
    return std::min<std::size_t>(
        states.size() - 1,
        static_cast<std::size_t>(
            std::lround((mjd - first_mjd) / gaia_size::DISTANCE_STEP_DAYS)));
}

/// Apparent diameter [mas] at the state nearest to @p mjd.
double apparent_diameter_mas(AstDynEngine& engine, const States& states,
                             double mjd, double diameter_km) {
    const auto& state = states[nearest_state_index(states, mjd)];
    const Eigen::Vector3d earth_m =
        engine.getEphemeris()
            ->getPosition(ephemeris::CelestialBody::EARTH, state.epoch)
            .to_eigen_si();
    const double distance_km =
        (state.position.to_eigen_si() - earth_m).norm() /
        constants::METERS_PER_KM;
    return diameter_km / distance_km * gaia_size::MAS_PER_RAD;
}

void widen(OpticalObservation& obs, double extra_mas) {
    const double extra_arcsec2 =
        std::pow(extra_mas / constants::MAS_PER_ARCSEC, 2);
    Eigen::Matrix2d cov = obs.radec_covariance_arcsec2.value_or(
        Eigen::Vector2d(std::pow(obs.sigma_ra.to_arcsec(), 2),
                        std::pow(obs.sigma_dec.to_arcsec(), 2))
            .asDiagonal());
    cov += extra_arcsec2 * Eigen::Matrix2d::Identity();
    obs.radec_covariance_arcsec2 = cov;
    obs.sigma_ra = astrometry::Angle::from_arcsec(std::sqrt(cov(0, 0)));
    obs.sigma_dec = astrometry::Angle::from_arcsec(std::sqrt(cov(1, 1)));
}

/// Heliocentric states over the epochs of the Gaia observations of @p all.
static States states_over_gaia(AstDynEngine& engine,
                               const std::vector<OpticalObservation>& all) {
    const auto [first, last] = std::ranges::minmax(
        all | std::views::filter(is_gaia) |
        std::views::transform([](const auto& obs) { return obs.time.mjd(); }));
    return states_over(engine, first, last);
}

}  // namespace

AstDynConfig with_target_diameter(
    AstDynConfig config, const std::vector<OpticalObservation>& observations) {
    const auto target = gaia_target_diameter(config, observations);
    if (target.is_wanted) config.fit_target_diameter_km = target.diameter_km;
    return config;
}

std::size_t widen_gaia_for_size(std::vector<OpticalObservation>& all,
                                const LoadedOrbit& orbit,
                                const AstDynConfig& config) {
    if (config.fit_gaia_fpr_size_factor <= 0.0 ||
        config.fit_target_diameter_km <= 0.0 ||
        std::ranges::none_of(all, is_gaia))
        return 0;
    AstDynEngine engine;
    engine.set_config(config);
    engine.set_initial_orbit(orbit.elements);
    const States states = states_over_gaia(engine, all);
    std::size_t widened = 0;
    for (auto& obs : std::views::filter(all, is_gaia)) {
        widen(obs, config.fit_gaia_fpr_size_factor *
                       apparent_diameter_mas(engine, states, obs.time.mjd(),
                                             config.fit_target_diameter_km));
        ++widened;
    }
    std::cout << "[fit] sigma di " << widened
              << " osservazioni Gaia FPR allargate per il diametro\n";
    return widened;
}

void report_photocentre(const std::string& name,
                        const GaiaTargetDiameter& target,
                        const AstDynConfig& config) {
    if (!config.fit_gaia_photocentre || !target.is_wanted) return;
    std::cout << "[fit] " << name << ": ";
    if (target.is_missing)
        std::cout << "ATTENZIONE: nessun diametro misurato, posizioni Gaia "
                     "non riportate al fotocentro (dare il diametro in "
                     "--asteroid-info)\n";
    else
        std::cout << "posizioni Gaia al fotocentro, diametro "
                  << target.diameter_km << " km\n";
}

void set_photocentre_used(astrometry::OrbitUsed& used,
                          const GaiaTargetDiameter& target,
                          const AstDynConfig& config) {
    if (!config.fit_gaia_photocentre) return;
    used.gaia_photocentre_diameter_km = target.diameter_km;
    used.is_gaia_diameter_missing = target.is_missing;
}

}  // namespace astdyn::pipeline
