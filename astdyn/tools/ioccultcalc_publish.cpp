/// ioccultcalc --publish-orbits: each --asteroid fitted to its observations
/// and written as <directory>/<id>.eq1, with a line in <id>.changelog.

#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>

#include "astdyn/FitProfile.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/pipeline/OrbitPublication.hpp"
#include "ioccultcalc_constants.hpp"
#include "ioccultcalc_parts.hpp"

namespace ioccultcalc {
namespace {

/// Where and how the orbits are published.
struct Publication {
    std::string directory;
    PublicationHeader header;
    const AstDynConfig& config;
};

std::string utc_iso(std::time_t instant) {
    char text[TIME_TEXT_SIZE];
    std::strftime(text, sizeof text, "%Y-%m-%dT%H:%MZ", std::gmtime(&instant));
    return text;
}

time::EpochTDB epoch_of(std::time_t instant) {
    const double days =
        static_cast<double>(instant) / constants::SECONDS_PER_DAY;
    return time::EpochTDB::from_jd(UNIX_EPOCH_JD + days);
}

std::string utc_now_iso() { return utc_iso(std::time(nullptr)); }

time::EpochTDB today() { return epoch_of(std::time(nullptr)); }

std::optional<LoadedOrbit> published_before(const std::string& path) {
    if (!std::filesystem::exists(path)) return std::nullopt;
    return load_orbit_eq1(path);
}

void write_publication(const std::string& id, const LoadedOrbit& orbit,
                       const Publication& to) {
    const std::string eq1 = to.directory + "/" + id + ".eq1";
    const auto previous = published_before(eq1);
    std::optional<OrbitChange> change;
    if (previous) change = orbit_change(*previous, orbit, to.config);
    std::ofstream(eq1) << published_eq1(id, orbit, to.header);
    std::ofstream(to.directory + "/" + id + ".changelog", std::ios::app)
        << changelog_line(orbit, to.header, change ? &*change : nullptr);
    std::cout << "[pubblica] " << id << " -> " << eq1 << "\n";
}

/// false when the fit failed: nothing is written for that asteroid.
bool published(const std::string& id, const LoadedOrbit& orbit,
               const Publication& to) {
    if (!orbit.fit.is_fitted) {
        std::cerr << "[pubblica] " << id << ": " << orbit.fit.fit_failure
                  << ", nessun .eq1\n";
        return false;
    }
    write_publication(id, orbit, to);
    return true;
}

OrbitFiles publication_orbit_files(const CommandLine& cli,
                                   std::size_t asteroid_count) {
    OrbitFiles files;
    files.elements_dir =
        option_or_key(cli, {"elements-dir", "objects.elements_dir"});
    if (cli.vm.count("eq1") && asteroid_count == 1)
        files.single_eq1 = cli.vm["eq1"].as<std::string>();
    return files;
}

std::string observations_dir_of(const CommandLine& cli,
                                const std::vector<std::string>& ids) {
    const std::string observations_dir = io::expand_home(
        cli.config.get<std::string>("objects.observations_dir", ""));
    if (ids.empty() || observations_dir.empty())
        throw std::invalid_argument(
            "--publish-orbits needs --asteroid and objects.observations_dir");
    return observations_dir;
}

/// The orbit of @p id fitted to its observations with the diameter of
/// --asteroid-info; nullopt without a starting orbit.
std::optional<LoadedOrbit> fitted_for_publication(
    const std::string& id, const std::optional<LoadedOrbit>& given,
    const CommandLine& cli, const AstDynConfig& config) {
    if (!given) return std::nullopt;
    const std::string rwo = observations_dir_of(cli, {id}) + "/" + id + ".rwo";
    return fitted_or_given_orbit(*given, rwo, config);
}

/// Fits and publishes every orbit of @p ids; how many failed.
static std::size_t failed_publications(const CommandLine& cli, Session& session,
                                       const std::vector<std::string>& ids,
                                       const Publication& to) {
    auto files = publication_orbit_files(cli, ids.size());
    files.is_offline = session.is_offline();
    const auto info = requested_asteroid_info(cli);
    io::HorizonsClient horizons;
    return std::ranges::count_if(ids, [&](const std::string& id) {
        const auto fitted = fitted_for_publication(
            id, load_orbit(id, files, today(), horizons), cli,
            with_given_diameter(session.config(), info, id));
        return !fitted || !published(id, *fitted, to);
    });
}

}  // namespace

bool has_publication_request(const CommandLine& cli) {
    return cli.vm.count("publish-orbits") > 0;
}

// observations_dir_of() is first called for its error, before any output.
int publication_exit_code(const CommandLine& cli, Session& session) {
    const auto ids = requested_targets(cli).asteroid_ids;
    (void)observations_dir_of(cli, ids);
    const Publication to{
        io::expand_home(cli.vm["publish-orbits"].as<std::string>()),
        {utc_now_iso(), astdyn::name_of(session.config().fit_profile)},
        session.config()};
    std::filesystem::create_directories(to.directory);
    load_observatory_codes(
        cli.config.get<std::string>("observatories.file", ""));
    return failed_publications(cli, session, ids, to) == 0 ? 0
                                                           : EXIT_FIT_FAILED;
}

}  // namespace ioccultcalc
