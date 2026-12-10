/**
 * @file AsteroidInfoReader.hpp
 * @brief Physical data of asteroids from a local CSV file (ioccultcalc --asteroid-info).
 *
 * An AstDyS .eq1 carries the orbit, H and G but neither the name nor the
 * diameter. This file supplies them, one row per asteroid, with a header row:
 *
 *     number,name,diameter,diameter_error
 *     4337,Arecibo,24.03,0.21
 *
 * number is required and is matched against the --asteroid designation; the
 * other columns are optional and may be empty. Diameters are in km. Columns
 * the reader does not know are ignored, so new ones can be added later
 * without breaking existing files.
 */

#ifndef ASTDYN_IO_ASTEROIDINFOREADER_HPP
#define ASTDYN_IO_ASTEROIDINFOREADER_HPP

#include <istream>
#include <map>
#include <optional>
#include <string>

namespace astdyn::io {

struct AsteroidInfo {
    std::string number;
    std::string name;                          ///< empty when not given
    std::optional<double> diameter_km;
    std::optional<double> diameter_error_km;
};

/// Rows keyed by number. Throws std::runtime_error, with file and line, on an
/// unreadable file, a missing number column, a bad value or a repeated number.
[[nodiscard]] std::map<std::string, AsteroidInfo> read_asteroid_info_csv(const std::string& path);
[[nodiscard]] std::map<std::string, AsteroidInfo> read_asteroid_info_csv(std::istream& input,
                                                                        const std::string& source_name);

} // namespace astdyn::io

#endif // ASTDYN_IO_ASTEROIDINFOREADER_HPP
