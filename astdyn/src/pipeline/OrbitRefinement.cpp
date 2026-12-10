/**
 * @file OrbitRefinement.cpp
 * @brief Phase 3b of the pipeline: refit of the orbit to the observations.
 */
#include "astdyn/pipeline/Orbit.hpp"

#include "astdyn/coordinates/EquinoctialElements.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/io/AstDysOrbitFitter.hpp"
#include "astdyn/io/CovarianceIO.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/observations/GaiaSSOReader.hpp"
#include "astdyn/observations/RWOReader.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <array>
#include <filesystem>
#include <tuple>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace astdyn::pipeline {

namespace {

std::vector<observations::OpticalObservation> read_fit_observations(
    const std::string& rwo_file) {
    auto observations = observations::RWOReader::readFile(rwo_file);
    // Gaia astrometry is in neither MPC nor AstDyS: without it the orbit of
    // (3830) stayed 70-85 km away from JPL's, which uses it.
    const std::filesystem::path rwo_path(rwo_file);
    const auto gaia_csv =
        (rwo_path.parent_path() / (rwo_path.stem().string() + "_gaia_fpr.csv"))
            .string();
    if (std::filesystem::exists(gaia_csv)) {
        auto gaia = observations::read_gaia_sso_csv(gaia_csv);
        std::cout << "[fit] " << rwo_path.stem().string() << ": " << gaia.size()
                  << " osservazioni Gaia FPR da " << gaia_csv << "\n";
        observations.insert(observations.end(), gaia.begin(), gaia.end());
    }
    return observations;
}

std::optional<astdyn::Matrix6d> fit_covariance(
    const OrbitDeterminationResult& outcome) {
    if (outcome.covariance.rows() != STATE_SIZE ||
        outcome.covariance.cols() != STATE_SIZE)
        return std::nullopt;
    astdyn::Matrix6d covariance;
    for (int row = 0; row < STATE_SIZE; ++row)
        for (int column = 0; column < STATE_SIZE; ++column)
            covariance(row, column) = outcome.covariance(row, column);
    return covariance;
}

void report_fit(const std::string& name,
                const OrbitDeterminationResult& outcome, bool has_covariance) {
    std::cout << "[fit] " << name << ": orbita raffinata su "
              << outcome.num_observations << " osservazioni, RMS "
              << outcome.rms_total_arcsec << " arcsec (" << outcome.num_rejected
              << " scartate, " << outcome.num_iterations << " iterazioni, "
              << outcome.exit_reason << ")"
              << (has_covariance ? ", covarianza dal fit" : "") << "\n";
}

/// Reports why the fit was not used; the AstDyS orbit stays in use.
std::nullopt_t keep_astdys_orbit(const std::string& name,
                                 const std::string& reason,
                                 const std::string& detail) {
    std::cout << "[fit] " << name << ": " << reason << " (" << detail
              << "), orbita AstDyS mantenuta\n";
    return std::nullopt;
}

OrbitDeterminationResult fit_to_observations(
    const LoadedOrbit& orbit, const std::string& rwo_file,
    const AstDynConfig& engine_config) {
    AstDynEngine fitter;
    AstDynConfig config = engine_config;
    config.verbose = false;
    fitter.set_config(config);
    fitter.set_initial_orbit(orbit.elements);
    for (const auto& observation : read_fit_observations(rwo_file))
        fitter.add_observation(observation);
    return fitter.fit_orbit();
}

/// Orbit and covariance stay paired: the fit covariance describes the orbit
/// in use; without one the starting covariance is kept.
LoadedOrbit paired_with_covariance(const OrbitDeterminationResult& outcome,
                                   const LoadedOrbit& orbit) {
    LoadedOrbit refined{outcome.orbit, fit_covariance(outcome), orbit.h_and_g};
    if (!refined.covariance_au_day)
        refined.covariance_au_day = orbit.covariance_au_day;
    return refined;
}

}  // namespace

std::optional<LoadedOrbit> refine_orbit(const LoadedOrbit& orbit,
                                        const std::string& rwo_file,
                                        const AstDynConfig& engine_config) {
    const std::string name = std::filesystem::path(rwo_file).stem().string();
    if (!std::ifstream(rwo_file).good())
        return keep_astdys_orbit(name, "osservazioni assenti", rwo_file);
    try {
        const auto outcome =
            fit_to_observations(orbit, rwo_file, engine_config);
        if (!outcome.converged)
            return keep_astdys_orbit(name, "NON convergente",
                                     outcome.exit_reason);
        report_fit(name, outcome, fit_covariance(outcome).has_value());
        return paired_with_covariance(outcome, orbit);
    } catch (const std::exception& e) {
        return keep_astdys_orbit(name, "errore", e.what());
    }
}

}  // namespace astdyn::pipeline
