/**
 * @file Eq1Writer.hpp
 * @brief Writes an orbit as an AstDyS OEF2.0 .eq1 file.
 */
#ifndef ASTDYN_IO_EQ1_WRITER_HPP
#define ASTDYN_IO_EQ1_WRITER_HPP

#include <string>
#include <vector>

#include "astdyn/io/CovarianceIO.hpp"

namespace astdyn::io {

/**
 * @brief The text of an OEF2.0 .eq1 file: header, @p comments as '!' lines,
 *        EQU, MJD, MAG and, when the covariance is not zero, its 21 COV
 *        values (upper triangle, row by row, as AstDyS writes them).
 *
 * The values are written with 17 significant digits, so that
 * CovarianceIO::read_eq1 gives @p orbit back bit for bit.
 */
[[nodiscard]] std::string format_eq1(const std::string& name,
                                     const AstDysOrbit& orbit,
                                     const std::vector<std::string>& comments);

}  // namespace astdyn::io

#endif  // ASTDYN_IO_EQ1_WRITER_HPP
