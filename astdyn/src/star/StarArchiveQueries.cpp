#include "StarArchiveQueries.hpp"

#include "../catalog/gaia/GaiaTapConstants.hpp"
#include "../catalog/gaia/GaiaTapHttp.hpp"
#include "astdyn/catalog/StarCsvReader.hpp"
#include "astdyn/catalog/gaia/types.h"
#include "astdyn/io/CsvTable.hpp"
#include "astdyn/io/FailedDownloads.hpp"
#include "astdyn/star/StarAnalysisConstants.hpp"

#include <sstream>
#include <string>

namespace astdyn::star::archive {
namespace {

using io::CsvTable;

constexpr const char* STAR_QUERY =
    "SELECT g.source_id, g.ra, g.dec, g.parallax, g.pmra, g.pmdec, "
    "g.ra_error, g.dec_error, g.parallax_error, g.pmra_error, g.pmdec_error, "
    "g.astrometric_params_solved, g.ra_dec_corr, g.ra_parallax_corr, "
    "g.ra_pmra_corr, g.ra_pmdec_corr, g.dec_parallax_corr, g.dec_pmra_corr, "
    "g.dec_pmdec_corr, g.parallax_pmra_corr, g.parallax_pmdec_corr, "
    "g.pmra_pmdec_corr, g.phot_g_mean_mag, g.phot_bp_mean_mag, "
    "g.phot_rp_mean_mag, g.ruwe, g.astrometric_excess_noise, "
    "g.non_single_star, g.duplicated_source, g.radial_velocity, "
    "g.radial_velocity_error, a.radius_flame, a.radius_gspphot "
    "FROM gaiadr3.gaia_source AS g LEFT OUTER JOIN "
    "gaiadr3.astrophysical_parameters AS a ON a.source_id = g.source_id "
    "WHERE g.source_id = ";

constexpr const char* HIPPARCOS_QUERY =
    "SELECT h.hip, h.ra, h.dec, h.pm_ra, h.pm_de, h.e_ra_rad, h.e_de_rad, "
    "h.e_pm_ra, h.e_pm_de FROM gaiadr3.hipparcos2_best_neighbour AS n "
    "JOIN public.hipparcos_newreduction AS h "
    "ON h.hip = n.original_ext_source_id WHERE n.source_id = ";

constexpr const char* TYCHO2_QUERY =
    "SELECT t.id, t.ra_mdeg, t.de_mdeg, t.pm_ra, t.pm_de, t.e_ra_mdeg, "
    "t.e_de_mdeg, t.e_pm_ra, t.e_pm_de "
    "FROM gaiadr3.tycho2tdsc_merge_best_neighbour AS n "
    "JOIN public.tycho2 AS t ON t.id = n.original_ext_source_id "
    "WHERE n.source_id = ";

std::string archive_csv(const std::string& adql) {
    const ioc::gaia::tap::HttpEndpoint endpoint{
        ioc::gaia::tap::SYNC_URL, ioc::gaia::tap::DEFAULT_TIMEOUT_SECONDS};
    try {
        return ioc::gaia::tap::post_form(endpoint,
                                         ioc::gaia::tap::QUERY_FORM_PREFIX +
                                             ioc::gaia::tap::url_encoded(adql));
    } catch (const ioc::gaia::GaiaException& error) {
        io::note_failed_download(ioc::gaia::tap::SERVICE_NAME, error.what());
        throw;
    }
}

/// The two axes' mean, the precision the comparison is reported with.
double mean_of(const CsvTable& table, const CsvTable::Row& row,
               const std::string& first, const std::string& second) {
    return (table.number(row, first).value_or(0.0) +
            table.number(row, second).value_or(0.0)) /
           2;
}

/// Where a catalogue keeps what a ReferenceStar needs; both catalogues
/// call the motion pm_ra, pm_de and its errors e_pm_ra, e_pm_de.
struct ReferenceColumns {
    const char* id;
    const char* ra;
    const char* dec;
    const char* sigma_ra;
    const char* sigma_dec;
    const char* name_prefix;
    double epoch_jyear;
};

constexpr ReferenceColumns HIPPARCOS{
    "hip", "ra", "dec", "e_ra_rad", "e_de_rad", "Hipparcos-2 HIP ",
    HIPPARCOS_EPOCH_JYEAR};
constexpr ReferenceColumns TYCHO2{
    "id", "ra_mdeg", "de_mdeg", "e_ra_mdeg", "e_de_mdeg", "Tycho-2 TYC ",
    TYCHO2_EPOCH_JYEAR};

CatalogMotion motion_from(const CsvTable& table, const CsvTable::Row& row) {
    return {table.number(row, "pm_ra").value_or(0.0),
            table.number(row, "pm_de").value_or(0.0),
            mean_of(table, row, "e_pm_ra", "e_pm_de")};
}

/// Nothing for a Tycho-2 star without a mean position (no motion either).
std::optional<ReferenceStar> reference_from(const CsvTable& table,
                                            const CsvTable::Row& row,
                                            const ReferenceColumns& columns) {
    const auto ra_deg = table.number(row, columns.ra);
    const auto dec_deg = table.number(row, columns.dec);
    if (!ra_deg || !dec_deg) return std::nullopt;
    return ReferenceStar{
        columns.name_prefix + table.text(row, columns.id).value_or(""),
        *ra_deg,
        *dec_deg,
        columns.epoch_jyear,
        mean_of(table, row, columns.sigma_ra, columns.sigma_dec),
        motion_from(table, row)};
}

void append_references(const std::string& query,
                       const ReferenceColumns& columns,
                       std::vector<ReferenceStar>& references) {
    std::istringstream answer(archive_csv(query));
    const CsvTable table(answer, "Gaia archive");
    for (const auto& row : table.rows())
        if (auto reference = reference_from(table, row, columns))
            references.push_back(*reference);
}

}  // namespace

std::optional<catalog::Star> gaia_dr3_star(std::int64_t source_id) {
    const std::string answer =
        archive_csv(STAR_QUERY + std::to_string(source_id));
    std::istringstream probe(answer);
    if (CsvTable(probe, "Gaia archive").rows().empty()) return std::nullopt;
    std::istringstream rows(answer);
    return catalog::read_gaia_star_csv(rows, "Gaia archive").front();
}

std::vector<ReferenceStar> reference_stars(std::int64_t source_id) {
    std::vector<ReferenceStar> references;
    const std::string id = std::to_string(source_id);
    append_references(HIPPARCOS_QUERY + id, HIPPARCOS, references);
    append_references(TYCHO2_QUERY + id, TYCHO2, references);
    return references;
}

}  // namespace astdyn::star::archive
