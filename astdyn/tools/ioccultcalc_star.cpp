/// ioccultcalc --analyze-star: the analysis of one star (or of every star
/// of a CSV) at an epoch, printed and written as JSON or XML.

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <algorithm>
#include <iterator>

#include "astdyn/star/StarAnalysisReport.hpp"
#include "astdyn/star/StarRecords.hpp"
#include "ioccultcalc_constants.hpp"
#include "ioccultcalc_parts.hpp"

namespace ioccultcalc {
namespace {

std::vector<star::StarRecord> requested_records(
    const StarSelection& selection) {
    if (!selection.star_file.empty())
        return star::star_records_from_csv(selection.star_file);
    if (!selection.source_id)
        throw std::invalid_argument("--analyze-star: a source_id or a CSV");
    return {star::star_record_from_gaia(std::stoll(*selection.source_id))};
}

star::AnalysisEpoch requested_epoch(const CommandLine& cli) {
    if (!cli.vm.count("epoch"))
        throw std::invalid_argument("--analyze-star needs --epoch <JD TDB>");
    return {time::EpochTDB::from_jd(cli.vm["epoch"].as<double>()),
            cli.vm["asteroid-distance"].as<double>()};
}

void write_text_file(const std::string& path, const std::string& text) {
    std::ofstream out(path, std::ios::binary);
    out << text;
    if (!out.good()) throw std::runtime_error("cannot write " + path);
    std::cout << "[ioccultcalc] Saved star analysis to " << path << "\n";
}

void write_reports(const CommandLine& cli,
                   const star::AnalysisReport& report) {
    std::cout << star::report_text(report);
    if (cli.vm.count("json-output"))
        write_text_file(cli.vm["json-output"].as<std::string>(),
                        star::report_json(report));
    if (cli.vm.count("xml-output"))
        write_text_file(cli.vm["xml-output"].as<std::string>(),
                        star::report_xml(report));
}

}  // namespace

star::StarAnalysisOptions requested_star_options(const CommandLine& cli) {
    core::IOCConfig config = cli.config;
    if (cli.vm.count("fit-profile") && !config.has("fit.profile"))
        config.set("fit.profile", cli.vm["fit-profile"].as<std::string>());
    return star::star_options_from(config);
}

bool has_star_analysis_request(const CommandLine& cli) {
    return cli.vm.count("analyze-star") > 0;
}

int star_analysis_exit_code(const CommandLine& cli, Session& session) {
    const auto selection =
        parse_star_selection(cli.vm["analyze-star"].as<std::string>());
    const auto epoch = requested_epoch(cli);
    const auto options =
        star::options_at(requested_star_options(cli), epoch);
    initialize_stars(selection, cli.config.get<std::string>(
                                    "catalog_config", kDefaultStarCatalogJson));
    const star::EphemerisStarDataProvider provider(
        session.planetary_ephemeris());
    std::vector<star::StarAnalysis> analyses;
    std::ranges::transform(
        requested_records(selection), std::back_inserter(analyses),
        [&](const auto& record) {
            return star::analyze(record, options, epoch, provider);
        });
    write_reports(cli, {analyses, options});
    shutdown_stars();
    return 0;
}

}  // namespace ioccultcalc
