/**
 * @file astdyn_weight_table.cpp
 * @brief Builds or updates the station weight table with the residuals of
 *        well-determined orbits (diffcorr.station_weight_table).
 *
 *   astdyn_weight_table --table weights.txt --elements-dir eq1 \
 *       --observations-dir obs [--since 2020-01-01] [--conf fit.yaml] 9091 ...
 *
 * For every id: <elements-dir>/<id>.eq1 and <observations-dir>/<id>.mpc.
 * Only observations made after those already counted are added.
 */
#include <boost/program_options.hpp>
#include <filesystem>
#include <iostream>

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/pipeline/Session.hpp"
#include "astdyn/pipeline/WeightTableUpdate.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace {

namespace po = boost::program_options;
namespace fs = std::filesystem;
using astdyn::observations::StationWeightTable;

constexpr int EXIT_USAGE = 2;

po::variables_map options_of(int argc, char** argv) {
    po::options_description options("astdyn_weight_table");
    options.add_options()("table", po::value<std::string>()->required())(
        "elements-dir", po::value<std::string>()->required())(
        "observations-dir", po::value<std::string>()->required())(
        "since", po::value<std::string>(), "YYYY-MM-DD, UTC")(
        "conf", po::value<std::string>(), "engine configuration")(
        "obscodes", po::value<std::string>(), "MPC ObsCodes.txt")(
        "ids", po::value<std::vector<std::string>>()->required());
    po::positional_options_description ids;
    ids.add("ids", -1);
    po::variables_map vm;
    po::store(po::command_line_parser(argc, argv)
                  .options(options)
                  .positional(ids)
                  .run(),
              vm);
    po::notify(vm);
    return vm;
}

double since_mjd(const po::variables_map& vm) {
    if (!vm.count("since")) return 0.0;
    int year = 0, month = 0, day = 0;
    const auto text = vm["since"].as<std::string>();
    if (std::sscanf(text.c_str(), "%d-%d-%d", &year, &month, &day) != 3)
        throw std::runtime_error("--since: expected YYYY-MM-DD");
    return astdyn::time::calendar_to_mjd(year, month, day);
}

astdyn::AstDynConfig engine_config(const po::variables_map& vm) {
    astdyn::AstDynEngine engine;
    if (vm.count("conf")) engine.load_config(vm["conf"].as<std::string>());
    return engine.config();
}

/// One object; failures are reported and the others go on.
void add_object(StationWeightTable& table, const std::string& id,
                const po::variables_map& vm,
                const astdyn::AstDynConfig& config) {
    const fs::path eq1 =
        fs::path(vm["elements-dir"].as<std::string>()) / (id + ".eq1");
    const fs::path mpc =
        fs::path(vm["observations-dir"].as<std::string>()) / (id + ".mpc");
    try {
        const auto orbit = astdyn::pipeline::load_orbit_eq1(eq1.string());
        const auto count = astdyn::pipeline::add_to_weight_table(
            table, {id, mpc.string(), since_mjd(vm)}, orbit, config);
        std::cout << "[pesi] " << id << ": " << count << " osservazioni\n";
    } catch (const std::exception& e) {
        std::cerr << "[pesi] " << id << ": " << e.what() << "\n";
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const auto vm = options_of(argc, argv);
        astdyn::pipeline::load_observatory_codes(
            vm.count("obscodes") ? vm["obscodes"].as<std::string>() : "");
        const auto config = engine_config(vm);
        const auto path = vm["table"].as<std::string>();
        auto table = StationWeightTable::read(path);
        for (const auto& id : vm["ids"].as<std::vector<std::string>>())
            add_object(table, id, vm, config);
        if (!table.write(path)) throw std::runtime_error(path + ": not written");
        std::cout << "[pesi] " << table.residual_count() << " residui in "
                  << path << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "astdyn_weight_table: " << e.what() << "\n";
        return EXIT_USAGE;
    }
}
