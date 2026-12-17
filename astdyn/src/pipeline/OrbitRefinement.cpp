/**
 * @file OrbitRefinement.cpp
 * @brief Phase 3b of the pipeline: refit of the orbit to the observations.
 */
#include "NewerObservations.hpp"
#include "OrbitRefinementConstants.hpp"
#include "astdyn/pipeline/GaiaFprObservations.hpp"
#include "astdyn/pipeline/Orbit.hpp"

#include "astdyn/coordinates/EquinoctialElements.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/io/AstDysOrbitFitter.hpp"
#include "astdyn/io/CovarianceIO.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/observations/GaiaSSOReader.hpp"
#include "astdyn/observations/MPCReader.hpp"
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

using Observations = std::vector<observations::OpticalObservation>;

/// What the orbit is fitted to.
struct FitObservations {
    Observations all;
    std::size_t newer_than_rwo_count = 0;
    std::size_t gaia_fpr_count = 0;

    /// Observations AstDyS did not fit: the orbit is then ours.
    [[nodiscard]] bool has_data_beyond_astdys() const {
        return newer_than_rwo_count > 0 || gaia_fpr_count > 0;
    }
};

/// <folder>/<stem><suffix>, next to the .rwo file.
std::string companion_file(const std::string& rwo_file,
                           const std::string& suffix) {
    const std::filesystem::path path(rwo_file);
    return (path.parent_path() / (path.stem().string() + suffix)).string();
}

void append(const Observations& more, Observations& all) {
    all.insert(all.end(), more.begin(), more.end());
}


void report_added(const std::string& file, std::size_t count,
                  const std::string& what) {
    std::cout << "[fit] " << std::filesystem::path(file).stem().string() << ": "
              << count << " osservazioni " << what << " da " << file << "\n";
}

void add_gaia_fpr(const std::string& gaia_csv, FitObservations& observations) {
    if (gaia_csv.empty()) return;
    const auto gaia = observations::read_gaia_sso_csv(gaia_csv);
    const std::size_t duplicates =
        drop_gaia_fpr_duplicates(gaia, observations.all);
    report_added(gaia_csv, gaia.size(), "Gaia FPR");
    if (duplicates > 0)
        std::cout << "[fit] " << duplicates
                  << " osservazioni Gaia gia' presenti sostituite da quelle "
                     "FPR\n";
    append(gaia, observations.all);
    observations.gaia_fpr_count = gaia.size();
}

FitObservations read_fit_observations(const std::string& rwo_file,
                                      const AstDynConfig& config) {
    FitObservations observations{
        observations::RWOReader::readFile(rwo_file)};
    const std::string mpc_file = companion_file(rwo_file, ".mpc");
    if (std::filesystem::exists(mpc_file)) {
        const auto newer =
            weighted_newer_observations(mpc_file, observations.all, config);
        report_added(mpc_file, newer.size(), "MPC successive al .rwo");
        observations.newer_than_rwo_count = newer.size();
        append(newer, observations.all);
    }
    // Gaia astrometry is in neither MPC nor AstDyS: without it the orbit of
    // (3830) stayed 70-85 km away from JPL's, which uses it.
    add_gaia_fpr(fit_gaia_fpr_file(rwo_file, config), observations);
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
    const LoadedOrbit& orbit, const Observations& observations,
    const AstDynConfig& engine_config) {
    AstDynEngine fitter;
    AstDynConfig config = engine_config;
    config.verbose = false;
    fitter.set_config(config);
    fitter.set_initial_orbit(orbit.elements);
    for (const auto& observation : observations)
        fitter.add_observation(observation);
    return fitter.fit_orbit();
}

/// Orbit and covariance stay paired: the fit covariance describes the orbit
/// in use; without one the starting covariance is kept.
LoadedOrbit paired_with_covariance(const OrbitDeterminationResult& outcome,
                                   const LoadedOrbit& orbit) {
    LoadedOrbit refined{outcome.orbit, fit_covariance(outcome), orbit.h_and_g,
                        orbit.source};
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
        const auto observations =
            read_fit_observations(rwo_file, engine_config);
        const auto outcome =
            fit_to_observations(orbit, observations.all, engine_config);
        if (!outcome.converged)
            return keep_astdys_orbit(name, "NON convergente",
                                     outcome.exit_reason);
        report_fit(name, outcome, fit_covariance(outcome).has_value());
        LoadedOrbit refined = paired_with_covariance(outcome, orbit);
        refined.source = observations.has_data_beyond_astdys()
                             ? ITALOCCULT_ORBIT_SOURCE
                             : orbit.source;
        return refined;
    } catch (const std::exception& e) {
        return keep_astdys_orbit(name, "errore", e.what());
    }
}

std::vector<observations::OpticalObservation> fit_observations(
    const std::string& rwo_file, const AstDynConfig& engine_config) {
    return read_fit_observations(rwo_file, engine_config).all;
}

}  // namespace astdyn::pipeline
