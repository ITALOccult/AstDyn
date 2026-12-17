/**
 * @file GaiaFprObservations.cpp
 * @brief The Gaia FPR astrometry of a fit: where it comes from, and the
 *        Gaia records it replaces.
 */
#include "astdyn/pipeline/GaiaFprObservations.hpp"

#include "OrbitRefinementConstants.hpp"
#include "astdyn/io/GaiaFprArchive.hpp"
#include "astdyn/observations/GaiaSSOConstants.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <optional>
#include <set>

namespace astdyn::pipeline {
namespace {

using Observations = std::vector<observations::OpticalObservation>;

/// <folder>/<stem><suffix>, next to the .rwo file.
std::string companion_file(const std::string& rwo_file,
                           const std::string& suffix) {
    const std::filesystem::path path(rwo_file);
    return (path.parent_path() / (path.stem().string() + suffix)).string();
}

/// The epoch of an observation to SAME_OBSERVATION_DAYS, the precision of
/// the MPC records: the same Gaia transit in two sources.
long long epoch_key(const observations::OpticalObservation& obs) {
    return std::llround(obs.time.mjd() / SAME_OBSERVATION_DAYS);
}

/// Number of the asteroid of <number>.rwo; nullopt for a designation.
std::optional<int> asteroid_number(const std::string& rwo_file) {
    const std::string stem = std::filesystem::path(rwo_file).stem().string();
    if (stem.empty() ||
        !std::all_of(stem.begin(), stem.end(),
                     [](unsigned char c) { return std::isdigit(c); }))
        return std::nullopt;
    return std::stoi(stem);
}

}  // namespace

std::string fit_gaia_fpr_file(const std::string& rwo_file,
                              const AstDynConfig& config) {
    if (config.fit_gaia_fpr == GaiaFprSource::OFF) return {};
    const std::string beside = companion_file(rwo_file, "_gaia_fpr.csv");
    if (std::filesystem::exists(beside)) return beside;
    if (config.fit_gaia_fpr == GaiaFprSource::COMPANION) return {};
    const auto number = asteroid_number(rwo_file);
    if (!number) return {};
    const auto cached =
        io::gaia_fpr::cached_csv(*number, config.fit_gaia_fpr_cache_dir);
    if (!cached)
        std::cout << "[fit] " << *number
                  << ": Gaia FPR non disponibile (fuori linea e non in "
                     "cache, o archivio Gaia irraggiungibile): fit senza "
                     "Gaia\n";
    return cached.value_or("");
}

std::size_t drop_gaia_fpr_duplicates(const Observations& gaia,
                                     Observations& all) {
    std::set<long long> epochs;
    for (const auto& obs : gaia) epochs.insert(epoch_key(obs));
    const std::size_t before = all.size();
    std::erase_if(all, [&epochs](const auto& obs) {
        return obs.observatory_code == observations::GAIA_FPR_STATION &&
               epochs.count(epoch_key(obs)) > 0;
    });
    return before - all.size();
}

}  // namespace astdyn::pipeline
