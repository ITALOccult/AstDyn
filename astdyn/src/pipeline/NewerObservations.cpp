/**
 * @file NewerObservations.cpp
 * @brief The MPC observations newer than the .rwo and their sigmas.
 */
#include "NewerObservations.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>

#include "OrbitRefinementConstants.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/observations/MPCReader.hpp"
#include "astdyn/observations/Occult4Astrometry.hpp"
#include "astdyn/observations/ReportedUncertainties.hpp"
#include "astdyn/observations/StationWeightTable.hpp"

namespace astdyn::pipeline {

namespace {

using Observations = std::vector<observations::OpticalObservation>;

/// The sigmas that observers reported in ADES, where the .rms file next to
/// the .mpc has them; the others keep the MPC default.
Observations with_reported_uncertainties(const std::string& mpc_file,
                                         Observations observations) {
    const auto uncertainties = observations::read_reported_uncertainties(
        observations::reported_uncertainties_path(mpc_file));
    if (uncertainties.empty()) return observations;
    const auto applied = observations::apply_reported_uncertainties(
        observations, uncertainties);
    std::cout << "[fit] " << std::filesystem::path(mpc_file).stem().string()
              << ": incertezze ADES per " << applied << " di "
              << observations.size() << " osservazioni MPC\n";
    return observations;
}

/// The sigmas of the configured station weight table.
Observations with_weight_table(const AstDynConfig& config,
                               const std::string& mpc_file,
                               Observations observations) {
    const auto table =
        observations::StationWeightTable::read(config.fit_station_weight_table);
    const auto applied =
        table.apply(observations, config.fit_station_weight_table_factor);
    std::cout << "[fit] " << std::filesystem::path(mpc_file).stem().string()
              << ": pesi dalla tabella per " << applied << " di "
              << observations.size() << " osservazioni MPC\n";
    return observations;
}

/// MPC observations made after the last one of the .rwo.
Observations read_newer_observations(const std::string& mpc_file,
                                     const Observations& rwo) {
    double last_mjd = 0.0;
    for (const auto& observation : rwo)
        last_mjd = std::max(last_mjd, observation.time.mjd());
    auto newer = observations::MPCReader::readFile(mpc_file);
    std::erase_if(newer, [last_mjd](const auto& observation) {
        return observation.time.mjd() <= last_mjd + SAME_OBSERVATION_DAYS;
    });
    return newer;
}

}  // namespace

Observations weighted_newer_observations(const std::string& mpc_file,
                                         const Observations& rwo,
                                         const AstDynConfig& config) {
    auto newer = read_newer_observations(mpc_file, rwo);
    if (config.fit_use_reported_uncertainties)
        newer = with_reported_uncertainties(mpc_file, std::move(newer));
    if (!config.fit_station_weight_table.empty())
        newer = with_weight_table(config, mpc_file, std::move(newer));
    return newer;
}

void replace_catalog_occultations(const std::string& asteroid,
                                  const Observations& occultations,
                                  Observations& all) {
    const auto dropped =
        observations::drop_catalog_occultations(occultations, all);
    std::cout << "[fit] " << asteroid << ": " << dropped
              << " occultazioni del catalogo (275, 244) sostituite da quelle "
                 "di Occult4\n";
}

/// The occultations of diffcorr.occultations (none when unset).
std::size_t add_occultations(const std::string& rwo_file,
                             const AstDynConfig& config, Observations& all) {
    if (config.fit_occultations_file.empty()) return 0;
    const std::string file = io::expand_home(config.fit_occultations_file);
    observations::Occult4Selection selection;
    selection.asteroid = std::filesystem::path(rwo_file).stem().string();
    selection.before_mjd_utc = config.fit_occultations_before_mjd;
    selection.sigmas = config.fit_occultations_sigmas;
    const auto occultations =
        observations::read_occult4_astrometry(file, selection);
    if (config.fit_occultations_replace_catalog)
        replace_catalog_occultations(selection.asteroid, occultations, all);
    std::cout << "[fit] " << selection.asteroid << ": " << occultations.size()
              << " osservazioni da occultazioni (Occult4) da " << file << "\n";
    all.insert(all.end(), occultations.begin(), occultations.end());
    return occultations.size();
}

}  // namespace astdyn::pipeline
