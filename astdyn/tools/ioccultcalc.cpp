// ioccultcalc: command-line front end of the occultation pipeline.
//
// Every computing step is a call to astdyn::pipeline
// (include/astdyn/pipeline/); this program only turns options and
// configuration keys into those calls (ioccultcalc_*.cpp).
// docs/API_PIPELINE.md describes the phases for programs that call them
// directly.

#include <cmath>
#include <iostream>
#include <optional>

#include "astdyn/GaiaFprMerge.hpp"
#include "astdyn/Version.hpp"
#include "astdyn/io/FailedDownloads.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/star/StarOptions.hpp"
#include "ioccultcalc_constants.hpp"
#include "ioccultcalc_parts.hpp"

namespace ioccultcalc {
namespace {

/// --only-observable: without it a search on (4337) returned six daytime
/// paths first.
void keep_observable(std::vector<Candidate>& candidates, Session& session) {
    if (candidates.empty()) return;
    const std::size_t found_count = candidates.size();
    candidates = filter_observable(candidates, session.planetary_ephemeris());
    std::cout << "[ioccultcalc] Osservabili " << candidates.size()
              << " eventi su " << found_count
              << " (Sole sotto -12 gradi, stella sopra 10 gradi)\n";
}

/// --star-offset-mas: shifts the star in RA (tests of the sensitivity to the
/// star position).
void shift_stars_in_ra(std::vector<Candidate>& candidates, double offset_mas) {
    if (offset_mas == 0.0) return;
    for (auto& candidate : candidates) {
        const double offset_deg =
            offset_mas / MAS_PER_DEGREE / std::cos(candidate.star.dec.to_rad());
        candidate.star.ra = astrometry::RightAscension::from_deg(
            candidate.star.ra.to_deg() + offset_deg);
    }
}

/// Phase 6: the occultation search.
std::vector<Candidate> searched_candidates(const Prediction& prediction,
                                           double mag_limit) {
    Session& session = prediction.session;
    const SearchSettings settings = requested_search_settings(
        prediction.cli, session.config().occultation_settings, mag_limit);
    const std::vector<std::string> naif_ids =
        parse_asteroid_list(prediction.targets.system_ids);
    const bool is_system_search =
        !prediction.targets.system_kernel.empty() && !naif_ids.empty();
    std::cout << "[ioccultcalc] Ricerca occultazioni con magnitudine < "
              << settings.max_mag_star << "..." << std::endl;
    std::vector<Candidate> candidates =
        is_system_search
            ? find_spk_system_occultations(
                  {naif_ids, prediction.targets.system_kernel,
                   prediction.bodies.window(), settings},
                  session.engine())
            : find_occultations(prediction.bodies, settings, session.engine());
    std::cout << "[ioccultcalc] Trovate " << candidates.size()
              << " potenziali occultazioni." << std::endl;
    return candidates;
}

/// Phase 8: filters on the found events.
void filter_candidates(const Prediction& prediction,
                       std::vector<Candidate>& candidates) {
    const auto& vm = prediction.cli.vm;
    if (vm.count("lat") && vm.count("lon"))
        candidates = filter_near_observer(candidates, vm["lat"].as<double>(),
                                          vm["lon"].as<double>());
    if (vm["only-observable"].as<bool>())
        keep_observable(candidates, prediction.session);
    if (prediction.stars.source_id)
        candidates = keep_star(candidates, *prediction.stars.source_id);
    shift_stars_in_ra(candidates, vm["star-offset-mas"].as<double>());
    if (vm["multibody"].as<bool>() && !candidates.empty())
        std::cerr << "[ioccultcalc] Warning: --multibody requested but not yet "
                     "implemented; using standard propagation.\n";
}

/// Phases 2-10 once the session is open and the targets are known.
void predict(const Prediction& prediction) {
    const CommandLine& cli = prediction.cli;
    const double default_mag_limit = prediction.stars.star_file.empty()
                                         ? DEFAULT_MAG_LIMIT
                                         : STAR_FILE_MAG_LIMIT;
    const double mag_limit =
        option_or_config<double>(cli, {"mag", "mag"}, default_mag_limit);
    const OutputFiles outputs = requested_outputs(cli);
    load_observatory_codes(
        cli.config.get<std::string>("observatories.file", ""));
    load_bodies(prediction);
    std::vector<Candidate> candidates =
        searched_candidates(prediction, mag_limit);
    apply_requested_uncertainty(prediction, candidates);
    filter_candidates(prediction, candidates);
    export_events(prediction, candidates, outputs);
}

/// Phase 1 of the session: off-line mode first, so that nothing that
/// follows can reach the network by mistake.
SessionOptions offline_aware_session_options(const CommandLine& cli) {
    const SessionOptions session_settings = session_options(cli.vm);
    if (session_settings.is_offline)
        std::cout
            << "[ioccultcalc] modalita' off-line: nessun accesso alla rete\n";
    io::set_offline_mode(core::Switch{session_settings.is_offline});
    return session_settings;
}

/// The fit choices of the command line, over those of the session.
void apply_requested_fit_options(const CommandLine& cli, Session& session) {
    const auto fit =
        requested_fit_options(cli.vm, cli.config, session.config());
    if (fit) session.set_fit_options(*fit);
}

bool has_targets(const Targets& targets) {
    return (!targets.asteroid_ids.empty() || !targets.system_ids.empty()) &&
           targets.start_jd != 0.0;
}

/// --star, and whether its star diameters widen the shadow.
StarSelection requested_star_selection(const CommandLine& cli) {
    StarSelection stars = parse_star_selection(
        cli.vm.count("star") ? cli.vm["star"].as<std::string>() : "");
    stars.diameter_source =
        requested_star_options(cli).diameter_source;
    return stars;
}

int missing_targets_exit_code(const po::options_description& options) {
    std::cerr << "Error: Missing asteroid list or jd-start (check CLI or "
                 "config file).\n";
    std::cout << options << "\n";
    return EXIT_ERROR;
}

/// Phase 1: session (engine, planetary ephemeris, off-line mode), then what
/// to compute.
int predicted_exit_code(const CommandLine& cli,
                        const po::options_description& options) {
    const SessionOptions session_settings = offline_aware_session_options(cli);
    const StarSelection stars = requested_star_selection(cli);
    Session session(session_settings);
    if (has_star_analysis_request(cli))
        return star_analysis_exit_code(cli, session);
    apply_requested_fit_options(cli, session);
    session.set_star_options(requested_star_options(cli));
    if (has_publication_request(cli))
        return publication_exit_code(cli, session);
    initialize_stars(stars, cli.config.get<std::string>(
                                "catalog_config", kDefaultStarCatalogJson));
    const Targets targets = requested_targets(cli);
    if (!has_targets(targets)) return missing_targets_exit_code(options);
    BodySet bodies(
        session.config(),
        TimeWindow::from_jd(targets.start_jd,
                            requested_duration_days(cli, targets.start_jd)));
    predict({cli, targets, stars, session, bodies});
    shutdown_stars();
    return fit_failure_exit_code(bodies);
}

/// --help and --version: printed, and nothing else is done.
bool has_information_request(const CommandLine& cli,
                             const po::options_description& options) {
    if (cli.vm.count("help"))
        std::cout << options << "\n";
    else if (cli.vm.count("version"))
        std::cout << "ioccultcalc " << Version::string << " (AstDyn)\n";
    else
        return false;
    return true;
}

/// A run that ended well but lacks data it tried to download is not a
/// success: the outputs are there, and the exit code says so.
int exit_code_with_downloads(int exit_code) {
    if (exit_code != 0 || io::failed_download_count() == 0) return exit_code;
    std::cerr << "[ioccultcalc] ATTENZIONE: scaricamenti non riusciti "
                 "(vedi [rete] sopra): il risultato e' senza quei dati, "
                 "codice di uscita "
              << EXIT_DOWNLOAD_FAILED << "\n";
    return EXIT_DOWNLOAD_FAILED;
}

int command_line_exit_code(int argc, char** argv) {
    const po::options_description options = cli_options();
    CommandLine cli;
    try {
        po::store(po::parse_command_line(argc, argv, options), cli.vm);
        po::notify(cli.vm);
    } catch (const std::exception& e) {
        std::cerr << "Error parsing options: " << e.what() << "\n";
        return EXIT_ERROR;
    }
    if (has_information_request(cli, options)) return 0;
    if (cli.vm.count("conf")) cli.config.load(cli.vm["conf"].as<std::string>());
    if (has_mpc_request(cli)) return mpc_download_exit_code(cli);
    return predicted_exit_code(cli, options);
}

}  // namespace
}  // namespace ioccultcalc

int main(int argc, char** argv) {
    try {
        return ioccultcalc::exit_code_with_downloads(
            ioccultcalc::command_line_exit_code(argc, argv));
    } catch (const astdyn::io::OfflineModeError& e) {
        std::cerr << "[ioccultcalc] ERRORE: " << e.what() << "\n";
        return ioccultcalc::EXIT_OFFLINE_REFUSED;
    } catch (const astdyn::gaia_fpr::MissingGaiaFprError& e) {
        std::cerr << "[ioccultcalc] ERRORE: " << e.what() << "\n";
        return ioccultcalc::EXIT_GAIA_FPR_MISSING;
    } catch (const std::exception& e) {
        std::cerr << "[ioccultcalc] ERRORE: " << e.what() << "\n";
        return ioccultcalc::EXIT_ERROR;
    }
}
