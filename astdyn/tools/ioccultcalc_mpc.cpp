#include <filesystem>
#include <iostream>

#include "astdyn/io/MPCClient.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/time/TimeConstants.hpp"
#include "ioccultcalc_constants.hpp"
#include "ioccultcalc_parts.hpp"

namespace ioccultcalc {
namespace {

using io::MPCClient;

/// --observations-since is a UTC date, like the observations.
MPCClient::Since requested_since(const po::variables_map& vm) {
    if (!vm.count("observations-since")) return std::nullopt;
    const double jd =
        parse_epoch_to_jd(vm["observations-since"].as<std::string>());
    return time::EpochUTC::from_mjd(jd - time::MJD_ZERO_JD);
}

/// Prints the outcome of one download; false when it failed.
bool report_download(const MPCClient::Result<std::size_t>& count,
                     const std::string& what, const std::string& path) {
    if (!count) {
        std::cerr << "[mpc] ERRORE: " << what << ": "
                  << io::describe(count.error()) << "\n";
        return false;
    }
    std::cout << "[mpc] " << what << ": " << *count << " in " << path << "\n";
    return true;
}

bool update_observatories(const CommandLine& cli, const MPCClient& client) {
    const std::string path =
        io::expand_home(cli.vm["update-observatories"].as<std::string>());
    return report_download(client.update_observatories(path),
                           "codici osservatorio", path);
}

/// Every asteroid is tried; false when any of them failed.
bool download_observations(const CommandLine& cli, const MPCClient& client) {
    const auto ids = requested_targets(cli).asteroid_ids;
    if (ids.empty())
        throw std::runtime_error("--download-observations needs --asteroid");
    const std::filesystem::path directory =
        io::expand_home(cli.vm["download-observations"].as<std::string>());
    const auto since = requested_since(cli.vm);
    bool is_complete = true;
    for (const auto& id : ids) {
        const std::string path = (directory / (id + ".mpc")).string();
        if (!report_download(client.save_observations(id, path, since),
                             "osservazioni di " + id, path))
            is_complete = false;
    }
    return is_complete;
}

}  // namespace

bool has_mpc_request(const CommandLine& cli) {
    return cli.vm.count("update-observatories") ||
           cli.vm.count("download-observations") ||
           cli.vm.count("observations-since");
}

int mpc_download_exit_code(const CommandLine& cli) {
    io::set_offline_mode(cli.vm["off-line-mode"].as<bool>());
    if (cli.vm.count("observations-since") &&
        !cli.vm.count("download-observations"))
        throw std::runtime_error(
            "--observations-since needs --download-observations");
    const MPCClient client;
    bool is_complete = true;
    if (cli.vm.count("update-observatories"))
        is_complete = update_observatories(cli, client);
    if (cli.vm.count("download-observations"))
        is_complete = download_observations(cli, client) && is_complete;
    return is_complete ? 0 : EXIT_ERROR;
}

}  // namespace ioccultcalc
