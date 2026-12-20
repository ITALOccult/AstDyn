#include "astdyn/star/StarRecords.hpp"

#include "StarArchiveQueries.hpp"
#include "astdyn/catalog/GaiaDR3Catalog.hpp"
#include "astdyn/catalog/StarCsvReader.hpp"
#include "astdyn/io/NetworkPolicy.hpp"

#include <stdexcept>

namespace astdyn::star {
namespace {

std::optional<catalog::Star> local_star(std::int64_t source_id) {
    auto& catalog = catalog::GaiaDR3Catalog::instance();
    if (!catalog.is_initialized()) return std::nullopt;
    return catalog.by_source_id(source_id);
}

}  // namespace

std::vector<StarRecord> star_records_from_csv(const std::string& path) {
    std::vector<StarRecord> records;
    for (auto& star : catalog::read_gaia_star_csv(path))
        records.push_back({std::move(star), "csv " + path});
    return records;
}

StarRecord star_record_from_gaia(std::int64_t source_id) {
    if (!io::is_offline_mode())
        if (auto star = archive::gaia_dr3_star(source_id))
            return {*star, "Gaia DR3 archive"};
    if (auto star = local_star(source_id))
        return {*star, "Gaia DR3 local catalogue"};
    throw std::runtime_error("Gaia DR3 " + std::to_string(source_id) +
                             ": not in the archive nor in the catalogue");
}

}  // namespace astdyn::star
