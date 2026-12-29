#include "SharedPerturbers.hpp"

#include <cstdint>
#include <filesystem>
#include <mutex>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include "astdyn/core/ProcessWide.hpp"
#include "astdyn/core/Switch.hpp"
#include "astdyn/io/PathUtils.hpp"

namespace astdyn::propagation {

namespace {

using ephemeris::AsteroidPerturbations;

/// The file as found on disk: one downloaded again must be read again.
struct FileVersion {
    std::string path;
    std::uintmax_t size = 0;
    std::filesystem::file_time_type written;

    bool operator==(const FileVersion&) const = default;
};

/// Everything that decides which bodies pull and where they are.
struct PerturberRequest {
    FileVersion file;
    std::vector<int> included;
    std::vector<int> excluded;
    int most_massive_count;
    bool is_default_set;
    bool is_default_30_set;

    bool operator==(const PerturberRequest&) const = default;
};

struct PerturberCache {
    std::mutex mutex;
    PerturberRequest request;
    std::shared_ptr<AsteroidPerturbations> perturbers;
    std::weak_ptr<const AsteroidPerturbations> in_use;
};

FileVersion file_version(const std::string& path) {
    FileVersion version{path, 0, {}};
    if (path.empty()) return version;
    const std::string expanded = io::expand_home(path);
    std::error_code ignored;  // a missing file is reported by the loading
    version.size = std::filesystem::file_size(expanded, ignored);
    version.written = std::filesystem::last_write_time(expanded, ignored);
    return version;
}

PerturberRequest request_of(const PropagatorSettings& settings) {
    return {file_version(settings.asteroid_ephemeris_file),
            settings.include_asteroids_list,
            settings.exclude_asteroids_list,
            settings.asteroid_count,
            settings.use_default_asteroid_set,
            settings.use_default_30_set};
}

void select_set(AsteroidPerturbations& asteroids,
                const PropagatorSettings& settings) {
    const bool is_selection = !settings.include_asteroids_list.empty() ||
                              settings.asteroid_count > 0;
    if (is_selection) {
        asteroids.loadSelection(settings.asteroid_count,
                                settings.include_asteroids_list);
    } else if (settings.use_default_asteroid_set) {
        asteroids.loadAstDynDefaultSet();
    } else if (settings.use_default_30_set) {
        asteroids.loadDefault30Asteroids();
    }
}

std::shared_ptr<AsteroidPerturbations> loaded_perturbers(
    const PropagatorSettings& settings) {
    auto asteroids = std::make_shared<AsteroidPerturbations>();
    select_set(*asteroids, settings);
    if (!settings.asteroid_ephemeris_file.empty())
        asteroids->loadSPK(settings.asteroid_ephemeris_file);
    asteroids->dropBodiesWithoutPositions();
    // The body being propagated must never attract itself: propagating
    // (1) Ceres with Ceres among the perturbers is a singular force.
    for (int number : settings.exclude_asteroids_list)
        asteroids->setAsteroidEnabled(number, core::Switch::Off);
    return asteroids;
}

/// @p perturbers for the force fields: the last one to go closes the file,
/// which otherwise stays open, and on Windows locked, as long as the cache.
std::shared_ptr<const AsteroidPerturbations> closing_the_file(
    std::shared_ptr<AsteroidPerturbations> perturbers) {
    const AsteroidPerturbations* bodies = perturbers.get();
    return {bodies, [owner = std::move(perturbers)](const auto*) {
                owner->releaseSPKFile();
            }};
}

std::shared_ptr<const AsteroidPerturbations> handed_out(PerturberCache& cache) {
    if (auto in_use = cache.in_use.lock()) return in_use;
    // Now, while it is the file of the request: a file replaced during the
    // use would be read with the index of the old one.
    cache.perturbers->reopenSPKFile();
    const auto perturbers = closing_the_file(cache.perturbers);
    cache.in_use = perturbers;
    return perturbers;
}

}  // namespace

std::shared_ptr<const AsteroidPerturbations> shared_perturbers(
    const PropagatorSettings& settings) {
    const PerturberRequest request = request_of(settings);
    PerturberCache& cache = core::process_wide<PerturberCache>();
    std::lock_guard<std::mutex> lock(cache.mutex);
    if (!cache.perturbers || cache.request != request) {
        cache.perturbers = loaded_perturbers(settings);
        cache.request = request;
        cache.in_use.reset();
    }
    return handed_out(cache);
}

}  // namespace astdyn::propagation
