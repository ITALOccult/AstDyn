/**
 * @file OrbitRefinement.cpp
 * @brief Phase 3b of the pipeline: refit of the orbit to the observations.
 */
#include "NewerObservations.hpp"
#include "OrbitRefinementConstants.hpp"
#include "astdyn/GaiaFprMerge.hpp"
#include "astdyn/pipeline/Orbit.hpp"
#include "astdyn/pipeline/OrbitNongrav.hpp"

#include "astdyn/coordinates/EquinoctialElements.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/io/AstDysOrbitFitter.hpp"
#include "astdyn/io/CovarianceIO.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/observations/GaiaSSOReader.hpp"
#include "astdyn/observations/MPCReader.hpp"
#include "astdyn/observations/Occult4Astrometry.hpp"
#include "astdyn/pipeline/FitOptions.hpp"
#include "astdyn/pipeline/GaiaSizeSigma.hpp"
#include "astdyn/observations/RWOReader.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <array>
#include <filesystem>
#include <tuple>
#include <fstream>
#include <iomanip>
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
    std::size_t occultation_count = 0;
    bool is_gaia_fpr_missing = false;

    /// Observations AstDyS did not fit: the orbit is then ours.
    [[nodiscard]] bool has_data_beyond_astdys() const {
        return newer_than_rwo_count > 0 || gaia_fpr_count > 0 ||
               occultation_count > 0;
    }
};

/// <folder>/<stem><suffix>, next to the .rwo file.
std::string companion_file(const std::string& rwo_file,
                           const std::string& suffix) {
    const std::filesystem::path path(rwo_file);
    return (path.parent_path() / (path.stem().string() + suffix)).string();
}



void report_added(const std::string& file, std::size_t count,
                  const std::string& what) {
    std::cout << "[fit] " << std::filesystem::path(file).stem().string() << ": "
              << count << " osservazioni " << what << " da " << file << "\n";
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
        observations.all.insert(observations.all.end(), newer.begin(),
                                newer.end());
    }
    // Gaia astrometry is in neither MPC nor AstDyS: without it the orbit of
    // (3830) stayed 70-85 km away from JPL's, which uses it.
    const auto gaia = gaia_fpr::merge(rwo_file, config, observations.all);
    observations.gaia_fpr_count = gaia.added_count;
    observations.is_gaia_fpr_missing = gaia.is_missing;
    observations.occultation_count =
        add_occultations(rwo_file, config, observations.all);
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

/// Reports why the fit was not used; the given orbit stays in use.
LoadedOrbit given_orbit(const LoadedOrbit& orbit, const std::string& name,
                        const std::string& reason, const std::string& detail) {
    std::cout << "[fit] " << name << ": " << reason << " (" << detail
              << "), orbita AstDyS mantenuta\n";
    LoadedOrbit kept = orbit;
    kept.fit = {};
    kept.fit.is_fit_requested = true;
    kept.fit.fit_failure = reason + " (" + detail + ")";
    return kept;
}

/// The observations of the fit, Gaia sigmas widened for size if asked.
FitObservations observations_for_fit(const std::string& rwo_file,
                                     const LoadedOrbit& orbit,
                                     const AstDynConfig& config) {
    auto observations = read_fit_observations(rwo_file, config);
    const auto widened = widen_gaia_for_size(observations.all, orbit, config);
    if (widened > 0)
        std::cout << "[fit] " << std::filesystem::path(rwo_file).stem().string()
                  << ": sigma di " << widened
                  << " osservazioni Gaia FPR allargate per il diametro\n";
    return observations;
}


/// O - C [mas] and chi-square of each occultation for the fitted orbit: over
/// 8 Carpino's rejection leaves it out.
void report_occultation_residuals(AstDynEngine& fitter) {
    for (const auto& r : fitter.orbit_residuals()) {
        if (r.observatory_code != observations::OCCULTATION_STATION) continue;
        std::cout << "[occultazione] MJD " << std::fixed
                  << std::setprecision(OCCULTATION_MJD_DIGITS) << r.time.mjd()
                  << " O-C RA " << r.residual_ra.to_arcsec() * MAS_PER_ARCSEC
                  << " Dec " << r.residual_dec.to_arcsec() * MAS_PER_ARCSEC
                  << " mas, chi2 " << r.chi_squared << std::defaultfloat
                  << std::setprecision(DEFAULT_STREAM_DIGITS) << "\n";
    }
}

OrbitDeterminationResult fit_to_observations(
    const LoadedOrbit& orbit, const Observations& observations,
    const AstDynConfig& engine_config) {
    AstDynEngine fitter;
    AstDynConfig config = with_fit_integrator(
        with_nongrav(engine_config, orbit.nongrav));
    config.verbose = false;
    fitter.set_config(config);
    fitter.set_initial_orbit(orbit.elements);
    for (const auto& observation : observations)
        fitter.add_observation(observation);
    const auto outcome = fitter.fit_orbit();
    if (!engine_config.fit_occultations_file.empty() && outcome.converged)
        report_occultation_residuals(fitter);
    return outcome;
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

/// The fitted orbit, named ITALOccult when it used data AstDyS did not.
LoadedOrbit refined_orbit(const OrbitDeterminationResult& outcome,
                          const LoadedOrbit& orbit,
                          const FitObservations& observations) {
    LoadedOrbit refined = paired_with_covariance(outcome, orbit);
    refined.source = observations.has_data_beyond_astdys()
                         ? ITALOCCULT_ORBIT_SOURCE
                         : orbit.source;
    refined.is_gaia_fpr_missing = observations.is_gaia_fpr_missing;
    refined.fit.is_fit_requested = true;
    refined.fit.is_fitted = true;
    refined.fit.has_gaia_fpr = observations.gaia_fpr_count > 0;
    refined.fit.observation_count = outcome.num_observations;
    refined.fit.rejected_count = outcome.num_rejected;
    refined.fit.rms_arcsec = outcome.rms_total_arcsec;
    return refined;
}

}  // namespace

LoadedOrbit fitted_or_given_orbit(const LoadedOrbit& orbit,
                                  const std::string& rwo_file,
                                  const AstDynConfig& engine_config) {
    const std::string name = std::filesystem::path(rwo_file).stem().string();
    if (!std::ifstream(rwo_file).good())
        return given_orbit(orbit, name, "osservazioni assenti", rwo_file);
    try {
        const auto observations =
            observations_for_fit(rwo_file, orbit, engine_config);
        const auto outcome =
            fit_to_observations(orbit, observations.all, engine_config);
        if (!outcome.converged)
            return given_orbit(orbit, name, "NON convergente",
                               outcome.exit_reason);
        report_fit(name, outcome, fit_covariance(outcome).has_value());
        return with_fitted_nongrav(
            refined_orbit(outcome, orbit, observations), outcome,
            engine_config.fit_nongrav_parameters, name);
    } catch (const gaia_fpr::MissingGaiaFprError&) {
        throw;
    } catch (const std::exception& e) {
        return given_orbit(orbit, name, "errore", e.what());
    }
}

std::vector<observations::OpticalObservation> fit_observations(
    const std::string& rwo_file, const AstDynConfig& engine_config) {
    return read_fit_observations(rwo_file, engine_config).all;
}

}  // namespace astdyn::pipeline
