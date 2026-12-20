/**
 * @file GaiaFprMerge.cpp
 * @brief The Gaia FPR astrometry of a fit: where it comes from, and the
 *        Gaia records it replaces.
 */
#include "astdyn/GaiaFprMerge.hpp"

#include "astdyn/io/GaiaFprArchive.hpp"
#include "astdyn/observations/GaiaSSOConstants.hpp"
#include "astdyn/observations/GaiaSSOReader.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <set>

namespace astdyn::gaia_fpr {
namespace {

using Observations = std::vector<observations::OpticalObservation>;

/// <folder>/<stem><suffix>, next to the observation file.
std::string companion_file(const std::string& observation_file,
                           const std::string& suffix) {
    const std::filesystem::path path(observation_file);
    return (path.parent_path() / (path.stem().string() + suffix)).string();
}

/// The epoch of an observation to SAME_OBSERVATION_DAYS, the precision of
/// the MPC records: the same Gaia transit in two sources.
long long epoch_key(const observations::OpticalObservation& obs) {
    return std::llround(obs.time.mjd() / SAME_OBSERVATION_DAYS);
}

/// Number of the asteroid of <number>.rwo; nullopt for a designation.
std::optional<int> asteroid_number(const std::string& observation_file) {
    const std::string stem =
        std::filesystem::path(observation_file).stem().string();
    if (stem.empty() ||
        !std::all_of(stem.begin(), stem.end(),
                     [](unsigned char c) { return std::isdigit(c); }))
        return std::nullopt;
    return std::stoi(stem);
}

void report_merge(const MergeResult& result) {
    std::cout << "[fit] " << std::filesystem::path(result.file).stem().string()
              << ": " << result.added_count
              << " osservazioni Gaia FPR da " << result.file << "\n";
    if (result.replaced_count > 0)
        std::cout << "[fit] " << result.replaced_count
                  << " osservazioni Gaia gia' presenti sostituite da quelle "
                     "FPR\n";
}

/// Asked of the archive: not off, no companion file, a numbered asteroid.
bool is_archive_wanted(const std::string& observation_file,
                       const AstDynConfig& config) {
    return config.fit_gaia_fpr == GaiaFprSource::ARCHIVE &&
           asteroid_number(observation_file).has_value();
}

void require_if_configured(const MergeResult& result,
                           const std::string& observation_file,
                           const AstDynConfig& config) {
    if (result.is_missing && config.fit_gaia_fpr_required)
        throw MissingGaiaFprError(
            "Gaia FPR richiesto (diffcorr.gaia_fpr_required) e non "
            "disponibile per " + observation_file);
}

}  // namespace

Provider archive_provider() {
    return [](int asteroid_number, const std::string& cache_dir) {
        return io::gaia_fpr::cached_csv(asteroid_number, cache_dir);
    };
}

std::string file_for(const std::string& observation_file,
                     const AstDynConfig& config, const Provider& provider) {
    if (config.fit_gaia_fpr == GaiaFprSource::OFF) return {};
    const std::string beside =
        companion_file(observation_file, "_gaia_fpr.csv");
    if (std::filesystem::exists(beside)) return beside;
    if (config.fit_gaia_fpr == GaiaFprSource::COMPANION) return {};
    const auto number = asteroid_number(observation_file);
    if (!number) return {};
    const auto cached = provider(*number, config.fit_gaia_fpr_cache_dir);
    if (!cached)
        std::cout << "[fit] " << *number
                  << ": Gaia FPR non disponibile (fuori linea e non in "
                     "cache, o archivio Gaia irraggiungibile): fit senza "
                     "Gaia\n";
    return cached.value_or("");
}

std::size_t drop_duplicates(const Observations& gaia, Observations& all) {
    std::set<long long> epochs;
    for (const auto& obs : gaia) epochs.insert(epoch_key(obs));
    const std::size_t before = all.size();
    std::erase_if(all, [&epochs](const auto& obs) {
        return obs.observatory_code == observations::GAIA_FPR_STATION &&
               epochs.count(epoch_key(obs)) > 0;
    });
    return before - all.size();
}

MergeResult merge(const std::string& observation_file,
                  const AstDynConfig& config, Observations& all,
                  const Provider& provider) {
    MergeResult result{file_for(observation_file, config, provider)};
    result.is_missing =
        result.file.empty() && is_archive_wanted(observation_file, config);
    require_if_configured(result, observation_file, config);
    if (result.file.empty()) return result;
    const auto gaia = observations::read_gaia_sso_csv(result.file);
    result.replaced_count = drop_duplicates(gaia, all);
    all.insert(all.end(), gaia.begin(), gaia.end());
    result.added_count = gaia.size();
    report_merge(result);
    return result;
}

}  // namespace astdyn::gaia_fpr
