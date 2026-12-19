/**
 * @file StarCsvReader.hpp
 * @brief Reads stars from a local CSV file with Gaia gaia_source column names.
 *
 * The file has a header row naming its columns as in the Gaia archive table
 * gaia_source; the columns can be in any order and unknown columns are
 * ignored. source_id, ra and dec are required. The other columns read are
 *
 *   parallax, pmra, pmdec, ra_error, dec_error, parallax_error, pmra_error,
 *   pmdec_error, astrometric_params_solved, the ten *_corr coefficients,
 *   phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe,
 *   astrometric_excess_noise, and for the apparent diameter of the star
 *   diameter_mas (mas) or, when that is absent, radius_flame or else
 *   radius_gspphot (solar radii, Gaia DR3 astrophysical_parameters) with the
 *   parallax.
 *
 * An empty field, or "null"/"nan", means the value is not available, as in
 * the archive's CSV output. Positions are ICRS at the Gaia epoch (J2016.0 for
 * DR3), in degrees; errors in mas and mas/yr.
 */

#ifndef ASTDYN_CATALOG_STARCSVREADER_HPP
#define ASTDYN_CATALOG_STARCSVREADER_HPP

#include "astdyn/catalog/CatalogTypes.hpp"
#include <istream>
#include <string>
#include <vector>

namespace astdyn::catalog {

/// Reads every star of @p path. Throws std::runtime_error, naming the file and
/// the line, when the file cannot be opened, a required column is missing or a
/// value cannot be read.
[[nodiscard]] std::vector<Star> read_gaia_star_csv(const std::string& path);

/// Same as read_gaia_star_csv(), from a stream; @p source_name is used in the
/// error messages.
[[nodiscard]] std::vector<Star> read_gaia_star_csv(
    std::istream& input, const std::string& source_name);

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_STARCSVREADER_HPP
