#pragma once
/// ADQL text of the GaiaClient queries.

#include <astdyn/catalog/gaia/types.h>

#include <cstdint>
#include <string>
#include <vector>

namespace ioc::gaia::adql {

/// gaia_source table of a data release (DR3 for unknown values).
std::string table_name(GaiaRelease release);

/// Stars within params.radius of the centre, brighter than max_magnitude.
std::string cone_query(GaiaRelease release, const QueryParams& params);

/// A box with the declared field names of the cone query.
struct BoxQuery {
    BoxRegion box;
    double max_magnitude;
};

/// Stars inside the RA/Dec limits, brighter than max_magnitude.
std::string box_query(GaiaRelease release, const BoxQuery& query);

/// The listed sources with their full astrometric error model.
std::string source_id_query(GaiaRelease release,
                            const std::vector<int64_t>& source_ids);

}  // namespace ioc::gaia::adql
