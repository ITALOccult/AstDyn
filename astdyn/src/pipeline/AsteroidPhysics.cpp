#include "astdyn/pipeline/AsteroidPhysics.hpp"

#include "astdyn/io/PathUtils.hpp"

#include <sqlite3.h>

#include <cstdlib>
#include <functional>
#include <iostream>
#include <mutex>  // std::call_once
#include <stdexcept>
#include <tuple>

namespace astdyn::pipeline {

namespace {

std::string local_catalog_path() {
    const std::string home = io::home_directory();
    return home.empty() ? std::string()
                        : home + "/.ioccultcalc/database/allnum.db";
}

/// Runs @p sql on allnum.db, calling @p on_row for each row; false if the query
/// could not run.
bool query_local_catalog(const char* sql,
                         const std::function<void(sqlite3_stmt*)>& on_row) {
    const std::string path = local_catalog_path();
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

/// "(1216) Askania" -> "Askania"; "(820987)" -> "".
std::string proper_name(std::string catalog_name) {
    const auto closing = catalog_name.find(')');
    if (closing == std::string::npos) return catalog_name;
    catalog_name = catalog_name.substr(closing + 1);
    const auto first = catalog_name.find_first_not_of(" \t");
    return (first == std::string::npos) ? std::string()
                                        : catalog_name.substr(first);
}

std::map<std::string, std::string> read_catalog_names() {
    std::map<std::string, std::string> names;
    const bool is_read = query_local_catalog(
        "SELECT number, name FROM allnum_asteroids WHERE name IS NOT NULL",
        [&](sqlite3_stmt* row) {
            const unsigned char* text = sqlite3_column_text(row, 1);
            if (!text) return;
            const std::string name =
                proper_name(reinterpret_cast<const char*>(text));
            if (!name.empty())
                names[std::to_string(sqlite3_column_int64(row, 0))] = name;
        });
    if (!is_read) {
        std::cout << "[nomi] catalogo non disponibile (" << local_catalog_path()
                  << "): " << "gli asteroidi compariranno con il solo numero\n";
        return names;
    }
    std::cout << "[nomi] " << names.size()
              << " nomi di asteroidi dal catalogo\n";
    return names;
}

std::map<std::string, std::pair<double, double>> read_catalog_diameters() {
    std::map<std::string, std::pair<double, double>> diameters;
    // Estimates from H with an assumed albedo are not measurements: excluded.
    const bool is_read = query_local_catalog(
        "SELECT number, diameter_km, diameter_sigma_km FROM allnum_asteroids "
        "WHERE diameter_km IS NOT NULL AND diameter_source != 'H+albedo 0.10'",
        [&](sqlite3_stmt* row) {
            diameters[std::to_string(sqlite3_column_int64(row, 0))] = {
                sqlite3_column_double(row, 1), sqlite3_column_double(row, 2)};
        });
    if (!is_read && !local_catalog_path().empty()) {
        std::cout << "[diametri] il catalogo non contiene i diametri misurati; "
                  << "eseguire tools/importa_diametri.py\n";
    }
    if (!diameters.empty())
        std::cout << "[diametri] " << diameters.size()
                  << " diametri misurati dal catalogo\n";
    return diameters;
}

AsteroidPhysics physics_from_local_sources(const std::string& id,
                                           const PhysicsSources& sources) {
    AsteroidPhysics body;
    if (sources.info) {
        body.name = sources.info->name;
        body.diameter_km = sources.info->diameter_km.value_or(0.0);
        body.diameter_sigma_km = sources.info->diameter_error_km.value_or(0.0);
    }
    if (body.diameter_km <= 0.0)
        std::tie(body.diameter_km, body.diameter_sigma_km) =
            catalog_asteroid_diameter(id);
    if (sources.h_and_g) std::tie(body.h_mag, body.g_slope) = *sources.h_and_g;
    return body;
}

/// Copies from @p properties what @p body still lacks.
void fill_empty_fields(const io::PhysicalProperties& properties,
                       bool has_h_and_g, AsteroidPhysics& body) {
    if (body.name.empty()) body.name = properties.name;
    if (body.diameter_km <= 0.0 && properties.diameter_km > 0.0)
        body.diameter_km = properties.diameter_km;
    if (!has_h_and_g) body.h_mag = properties.h_mag;
}

/// Horizons fills only what the local sources left empty.
void complete_from_horizons(const std::string& id, bool has_h_and_g,
                            io::HorizonsClient& horizons,
                            AsteroidPhysics& body) {
    const bool is_complete =
        !body.name.empty() && body.diameter_km > 0.0 && has_h_and_g;
    if (is_complete) return;
    const auto properties = horizons.query_physical_properties(id);
    if (properties) fill_empty_fields(*properties, has_h_and_g, body);
}

}  // namespace

std::map<std::string, io::AsteroidInfo> read_asteroid_info(
    const std::string& path) {
    return io::read_asteroid_info_csv(io::expand_home(path));
}

AsteroidPhysics resolve_asteroid_physics(const std::string& id,
                                         const PhysicsSources& sources,
                                         io::HorizonsClient& horizons) {
    AsteroidPhysics body = physics_from_local_sources(id, sources);
    if (!sources.is_offline)
        complete_from_horizons(id, sources.h_and_g.has_value(), horizons, body);
    if (sources.is_offline && body.diameter_km <= 0.0)
        throw std::runtime_error(
            "diameter of '" + id +
            "' unknown (off-line mode: give it in --asteroid-info)");
    if (sources.is_offline && !sources.h_and_g)
        throw std::runtime_error(
            "H and G of '" + id +
            "' unknown (off-line mode: the .eq1 has no MAG record)");
    if (body.diameter_km <= 0.0) body.diameter_km = kDefaultAsteroidDiameterKm;
    return body;
}

std::string catalog_asteroid_name(const std::string& number) {
    static std::once_flag once;
    static std::map<std::string, std::string> names;
    std::call_once(once, [] { names = read_catalog_names(); });
    const auto found = names.find(number);
    return (found != names.end()) ? found->second : std::string();
}

std::pair<double, double> catalog_asteroid_diameter(const std::string& number) {
    static std::once_flag once;
    static std::map<std::string, std::pair<double, double>> diameters;
    std::call_once(once, [] { diameters = read_catalog_diameters(); });
    const auto found = diameters.find(number);
    return (found != diameters.end()) ? found->second
                                      : std::make_pair(0.0, 0.0);
}

}  // namespace astdyn::pipeline
