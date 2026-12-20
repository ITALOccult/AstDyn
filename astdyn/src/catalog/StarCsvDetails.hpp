/**
 * @file StarCsvDetails.hpp
 * @brief The optional columns of a star CSV: size, multiplicity, radial
 * velocity.
 */
#ifndef ASTDYN_CATALOG_STAR_CSV_DETAILS_HPP
#define ASTDYN_CATALOG_STAR_CSV_DETAILS_HPP

#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/io/CsvTable.hpp"

namespace astdyn::catalog {

/// What is absent from @p row stays absent in @p details, not zero.
void read_details(const io::CsvTable& table, const io::CsvTable::Row& row,
                  StarDetails& details);

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_STAR_CSV_DETAILS_HPP
