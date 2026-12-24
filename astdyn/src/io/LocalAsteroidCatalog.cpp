/**
 * @file LocalAsteroidCatalog.cpp
 * @brief Queries of ~/.ioccultcalc/database/allnum.db.
 */
#include "astdyn/io/LocalAsteroidCatalog.hpp"

#include "astdyn/io/PathUtils.hpp"

#include <sqlite3.h>

#include <iostream>
#include <map>
#include <mutex>

namespace astdyn::io {
namespace {

using Diameters = std::map<std::string, std::pair<double, double>>;

Diameters read_diameters() {
    Diameters diameters;
    const bool is_read = query_local_asteroid_catalog(
        "SELECT number, diameter_km, diameter_sigma_km FROM allnum_asteroids "
        "WHERE diameter_km IS NOT NULL AND diameter_source != 'H+albedo 0.10'",
        [&](sqlite3_stmt* row) {
            diameters[std::to_string(sqlite3_column_int64(row, 0))] = {
                sqlite3_column_double(row, 1), sqlite3_column_double(row, 2)};
        });
    static std::once_flag once;
    if (!is_read && !local_asteroid_catalog_path().empty())
        std::call_once(once, [] {
            std::cout << "[diametri] il catalogo non contiene i diametri "
                         "misurati; eseguire tools/ioccultcalc_setup.py "
                         "--diameters\n";
        });
    if (!diameters.empty())
        std::cout << "[diametri] " << diameters.size()
                  << " diametri misurati dal catalogo\n";
    return diameters;
}

}  // namespace

std::string local_asteroid_catalog_path() {
    const std::string home = home_directory();
    return home.empty() ? std::string()
                        : home + "/.ioccultcalc/database/allnum.db";
}

bool query_local_asteroid_catalog(
    const char* sql, const std::function<void(sqlite3_stmt*)>& on_row) {
    const std::string path = local_asteroid_catalog_path();
    if (path.empty()) return false;
    sqlite3* connection = nullptr;
    if (sqlite3_open_v2(path.c_str(), &connection, SQLITE_OPEN_READONLY,
                        nullptr) != SQLITE_OK) {
        if (connection) sqlite3_close(connection);
        return false;
    }
    sqlite3_stmt* statement = nullptr;
    const bool is_prepared = sqlite3_prepare_v2(connection, sql, -1, &statement,
                                                nullptr) == SQLITE_OK;
    if (is_prepared) {
        while (sqlite3_step(statement) == SQLITE_ROW) on_row(statement);
        sqlite3_finalize(statement);
    }
    sqlite3_close(connection);
    return is_prepared;
}

// Read again while empty, and for another home directory: the iPad sets HOME
// and downloads allnum.db after the start.
std::pair<double, double> measured_asteroid_diameter(
    const std::string& number) {
    static std::mutex mutex;
    static Diameters diameters;
    static std::string path_read;
    const std::lock_guard<std::mutex> lock(mutex);
    const std::string path = local_asteroid_catalog_path();
    if (diameters.empty() || path != path_read) diameters = read_diameters();
    path_read = path;
    const auto found = diameters.find(number);
    return found != diameters.end() ? found->second : std::make_pair(0.0, 0.0);
}

}  // namespace astdyn::io
