#pragma once
/**
 * @file LocalAsteroidCatalog.hpp
 * @brief The local catalogue of the numbered asteroids,
 *        ~/.ioccultcalc/database/allnum.db: names and measured diameters.
 */

#include <functional>
#include <string>
#include <utility>

struct sqlite3_stmt;

namespace astdyn::io {

/// Path of allnum.db; empty without a home directory.
[[nodiscard]] std::string local_asteroid_catalog_path();

/// Runs @p sql on allnum.db, calling @p on_row for each row; false if the query
/// could not run.
bool query_local_asteroid_catalog(
    const char* sql, const std::function<void(sqlite3_stmt*)>& on_row);

/// {diameter_km, sigma_km} measured (SBDB: IRAS, WISE, Akari, radar,
/// occultations); {0,0} if none. Estimates from H with an assumed albedo are
/// not measurements and are never returned.
[[nodiscard]] std::pair<double, double> measured_asteroid_diameter(
    const std::string& number);

}  // namespace astdyn::io
