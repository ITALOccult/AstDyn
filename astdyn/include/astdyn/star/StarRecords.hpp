/**
 * @file StarRecords.hpp
 * @brief The stars star::analyze is asked about: from a CSV file or by Gaia
 * DR3 source_id.
 */

#ifndef ASTDYN_STAR_STAR_RECORDS_HPP
#define ASTDYN_STAR_STAR_RECORDS_HPP

#include "astdyn/star/StarAnalysis.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace astdyn::star {

/// Every star of a CSV of gaia_source columns (StarCsvReader.hpp).
[[nodiscard]] std::vector<StarRecord> star_records_from_csv(
    const std::string& path);

/**
 * @brief The star with this source_id: the whole Gaia DR3 archive row
 * (with radius_flame, non_single_star, duplicated_source, radial velocity)
 * on line; off line, the local catalogue. Throws std::runtime_error when
 * neither has it.
 */
[[nodiscard]] StarRecord star_record_from_gaia(std::int64_t source_id);

}  // namespace astdyn::star

#endif  // ASTDYN_STAR_STAR_RECORDS_HPP
