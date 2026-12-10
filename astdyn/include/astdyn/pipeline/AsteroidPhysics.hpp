#pragma once
/**
 * @file AsteroidPhysics.hpp
 * @brief Phase 4 of the occultation pipeline: physical data of each asteroid.
 *
 * Name, diameter (with its uncertainty), H and G. They set the shadow width,
 * the event duration, the magnitude drop and the occelmnt <Object> record.
 *
 * Sources, first wins: the asteroid-info CSV, the local diameter catalogue
 * (~/.ioccultcalc/database/allnum.db), H and G from the .eq1 MAG record, then
 * JPL Horizons for what is still missing (never in off-line mode).
 *
 * @code
 * using namespace astdyn::pipeline;
 * const auto info = read_asteroid_info("asteroids.csv");
 * PhysicsSources sources{&info.at("9091"), orbit.h_and_g, true};
 * const AsteroidPhysics body = resolve_asteroid_physics("9091", sources, horizons);
 * @endcode
 */

#include "astdyn/io/AsteroidInfoReader.hpp"
#include "astdyn/io/HorizonsClient.hpp"

#include <map>
#include <optional>
#include <string>
#include <utility>

namespace astdyn::pipeline {

/// Physical data of one body as written to the occelmnt <Object> and <Orbit> records.
struct AsteroidPhysics {
    std::string name;                ///< empty: the number is used
    double diameter_km = 0.0;
    double diameter_sigma_km = 0.0;  ///< 0 when not known
    double h_mag = 0.0;
    double g_slope = 0.15;
};

/// Diameter used when no source knows it, outside off-line mode.
inline constexpr double kDefaultAsteroidDiameterKm = 100.0;

/// Inputs from which the physical data of one asteroid are taken.
struct PhysicsSources {
    const io::AsteroidInfo* info = nullptr;               ///< asteroid-info CSV row, if any
    std::optional<std::pair<double, double>> h_and_g;    ///< .eq1 MAG record
    bool is_offline = false;
};

/**
 * @brief Reads the asteroid-info CSV (number,name,diameter,diameter_error in km).
 * @see docs/FORMATS.md section 6.
 */
[[nodiscard]] std::map<std::string, io::AsteroidInfo> read_asteroid_info(const std::string& path);

/**
 * @brief Physical data of @p id from @p sources, completed from Horizons.
 *
 * An unknown diameter becomes kDefaultAsteroidDiameterKm, so the diameter
 * filter can still act on the body.
 * @throws std::runtime_error in off-line mode when the diameter or H and G
 *         are unknown: an incomplete data set is an error there.
 */
[[nodiscard]] AsteroidPhysics resolve_asteroid_physics(const std::string& id, const PhysicsSources& sources,
                                                       io::HorizonsClient& horizons);

/// Proper name of a numbered asteroid from allnum.db ("(1216) Askania" -> "Askania"); empty if none.
[[nodiscard]] std::string catalog_asteroid_name(const std::string& number);

/// {diameter_km, sigma_km} measured (SBDB: IRAS, WISE, Akari, radar, occultations); {0,0} if none.
[[nodiscard]] std::pair<double, double> catalog_asteroid_diameter(const std::string& number);

} // namespace astdyn::pipeline
