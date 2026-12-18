#include "astdyn/catalog/StarCsvReader.hpp"
#include "astdyn/io/CsvTable.hpp"
#include "astdyn/astrometry/StarDiameter.hpp"
#include "astdyn/catalog/CatalogLimits.hpp"
#include "astdyn/core/Constants.hpp"

#include <fstream>
#include <stdexcept>

namespace astdyn::catalog {

namespace {

using io::CsvTable;

double value_or(const CsvTable& table, const CsvTable::Row& row,
                const std::string& column, double fallback) {
    return table.number(row, column).value_or(fallback);
}

void check_position(const CsvTable& table, const CsvTable::Row& row,
                    double ra_deg, double dec_deg) {
    const bool is_valid = ra_deg >= 0.0 &&
                          ra_deg < astdyn::constants::FULL_CIRCLE_DEG &&
                          dec_deg >= -astdyn::constants::RIGHT_ANGLE_DEG &&
                          dec_deg <= astdyn::constants::RIGHT_ANGLE_DEG;
    if (!is_valid)
        throw std::runtime_error(table.source_name() + ", line " +
                                 std::to_string(row.line_number) +
                                 ": ra/dec out of range (degrees expected)");
}

std::int64_t required_source_id(const CsvTable& table,
                                const CsvTable::Row& row) {
    const auto source_id = table.integer(row, "source_id");
    if (!source_id)
        throw std::runtime_error(table.source_name() + ", line " +
                                 std::to_string(row.line_number) +
                                 ": source_id is empty");
    return *source_id;
}

void read_astrometry(const CsvTable& table, const CsvTable::Row& row,
                     Star& star) {
    const auto ra_deg = table.number(row, "ra");
    const auto dec_deg = table.number(row, "dec");
    if (!ra_deg || !dec_deg)
        throw std::runtime_error(table.source_name() + ", line " +
                                 std::to_string(row.line_number) +
                                 ": ra and dec are required");
    check_position(table, row, *ra_deg, *dec_deg);
    star.ra = RightAscension(Angle::from_deg(*ra_deg));
    star.dec = Declination(Angle::from_deg(*dec_deg));
    star.parallax = Parallax::from_mas(value_or(table, row, "parallax", 0.0));
    star.pm_ra_cosdec =
        ProperMotion::from_mas_yr(value_or(table, row, "pmra", 0.0));
    star.pm_dec = ProperMotion::from_mas_yr(value_or(table, row, "pmdec", 0.0));
}

void read_errors(const CsvTable& table, const CsvTable::Row& row, Star& star) {
    star.ra_error_mas = value_or(table, row, "ra_error", 0.0);
    star.dec_error_mas = value_or(table, row, "dec_error", 0.0);
    star.parallax_error_mas = value_or(table, row, "parallax_error", 0.0);
    star.pmra_error_mas_yr = value_or(table, row, "pmra_error", 0.0);
    star.pmdec_error_mas_yr = value_or(table, row, "pmdec_error", 0.0);
    star.astrometric_params_solved = static_cast<int>(
        table.integer(row, "astrometric_params_solved").value_or(0));
}

void read_correlations(const CsvTable& table, const CsvTable::Row& row,
                       Star& star) {
    star.ra_dec_corr = value_or(table, row, "ra_dec_corr", 0.0);
    star.ra_parallax_corr = value_or(table, row, "ra_parallax_corr", 0.0);
    star.ra_pmra_corr = value_or(table, row, "ra_pmra_corr", 0.0);
    star.ra_pmdec_corr = value_or(table, row, "ra_pmdec_corr", 0.0);
    star.dec_parallax_corr = value_or(table, row, "dec_parallax_corr", 0.0);
    star.dec_pmra_corr = value_or(table, row, "dec_pmra_corr", 0.0);
    star.dec_pmdec_corr = value_or(table, row, "dec_pmdec_corr", 0.0);
    star.parallax_pmra_corr = value_or(table, row, "parallax_pmra_corr", 0.0);
    star.parallax_pmdec_corr = value_or(table, row, "parallax_pmdec_corr", 0.0);
    star.pmra_pmdec_corr = value_or(table, row, "pmra_pmdec_corr", 0.0);
}

void read_photometry_and_quality(const CsvTable& table,
                                 const CsvTable::Row& row, Star& star) {
    star.g_mag = value_or(table, row, "phot_g_mean_mag", MISSING_MAGNITUDE);
    star.bp_mag = value_or(table, row, "phot_bp_mean_mag", MISSING_MAGNITUDE);
    star.rp_mag = value_or(table, row, "phot_rp_mean_mag", MISSING_MAGNITUDE);
    const bool has_colour =
        star.bp_mag != MISSING_MAGNITUDE && star.rp_mag != MISSING_MAGNITUDE;
    star.bp_rp = has_colour ? star.bp_mag - star.rp_mag : 0.0;
    star.ruwe = value_or(table, row, "ruwe", 0.0);
    star.astrometric_excess_noise =
        value_or(table, row, "astrometric_excess_noise", 0.0);
}

/// diameter_mas, when given, is the diameter itself; otherwise a Gaia radius
/// with the parallax gives it: radius_flame first, the one Occult4 uses,
/// then radius_gspphot. None: unknown (0).
void read_angular_diameter(const CsvTable& table, const CsvTable::Row& row,
                           Star& star) {
    if (const auto diameter_mas = table.number(row, "diameter_mas")) {
        star.angular_diameter_mas = *diameter_mas;
        return;
    }
    auto radius_solar = table.number(row, "radius_flame");
    if (!radius_solar) radius_solar = table.number(row, "radius_gspphot");
    if (!radius_solar) return;
    star.angular_diameter_mas = astrometry::angular_diameter_from_radius_mas(
        *radius_solar, star.parallax.to_mas());
}

Star star_from_row(const CsvTable& table, const CsvTable::Row& row) {
    Star star;
    star.source_id = required_source_id(table, row);
    read_astrometry(table, row, star);
    read_errors(table, row, star);
    read_correlations(table, row, star);
    read_photometry_and_quality(table, row, star);
    read_angular_diameter(table, row, star);
    return star;
}

std::vector<Star> stars_from_table(const CsvTable& table) {
    table.require_columns({"source_id", "ra", "dec"});
    std::vector<Star> stars;
    stars.reserve(table.rows().size());
    for (const auto& row : table.rows())
        stars.push_back(star_from_row(table, row));
    if (stars.empty())
        throw std::runtime_error(table.source_name() + ": no stars");
    return stars;
}

}  // namespace

std::vector<Star> read_gaia_star_csv(std::istream& input,
                                     const std::string& source_name) {
    return stars_from_table(io::CsvTable(input, source_name));
}

std::vector<Star> read_gaia_star_csv(const std::string& path) {
    return stars_from_table(io::CsvTable::from_file(path));
}

}  // namespace astdyn::catalog
