#include "GaiaAdql.hpp"

#include "GaiaTapConstants.hpp"

#include <iomanip>
#include <sstream>

namespace ioc::gaia::adql {

namespace {

/// SELECT ... FROM table, with region decimals set for what follows.
void write_region_head(std::ostringstream& text, GaiaRelease release) {
    text << std::fixed << std::setprecision(tap::REGION_DECIMALS);
    text << tap::REGION_SELECT << tap::BASIC_COLUMNS << " ";
    text << "FROM " << table_name(release) << " ";
}

}  // namespace

std::string table_name(GaiaRelease release) {
    switch (release) {
        case GaiaRelease::DR2:
            return tap::TABLE_DR2;
        case GaiaRelease::EDR3:
            return tap::TABLE_EDR3;
        default:
            return tap::TABLE_DR3;
    }
}

std::string cone_query(GaiaRelease release, const QueryParams& params) {
    std::ostringstream text;
    write_region_head(text, release);
    text << "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), ";
    text << "CIRCLE('ICRS', " << params.ra_center << ", "
         << params.dec_center << ", " << params.radius << ")) ";
    text << "AND phot_g_mean_mag < " << params.max_magnitude;
    return text.str();
}

std::string box_query(GaiaRelease release, const BoxQuery& query) {
    const BoxRegion& box = query.box;
    std::ostringstream text;
    write_region_head(text, release);
    text << "WHERE ra >= " << box.ra_min << " AND ra <= " << box.ra_max
         << " ";
    text << "AND dec >= " << box.dec_min << " AND dec <= " << box.dec_max
         << " ";
    text << "AND phot_g_mean_mag < " << query.max_magnitude;
    return text.str();
}

std::string source_id_query(GaiaRelease release,
                            const std::vector<int64_t>& source_ids) {
    std::ostringstream text;
    text << "SELECT " << tap::BASIC_COLUMNS << ", "
         << tap::ERROR_MODEL_COLUMNS << " ";
    text << "FROM " << table_name(release) << " ";
    text << "WHERE source_id IN (";
    for (std::size_t i = 0; i < source_ids.size(); ++i) {
        if (i > 0) text << ", ";
        text << source_ids[i];
    }
    text << ")";
    return text.str();
}

}  // namespace ioc::gaia::adql
