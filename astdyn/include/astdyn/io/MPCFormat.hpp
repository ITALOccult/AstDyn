/**
 * @file MPCFormat.hpp
 * @brief Columns and constants of the MPC 80-column observation format.
 */
#ifndef ASTDYN_IO_MPC_FORMAT_HPP
#define ASTDYN_IO_MPC_FORMAT_HPP

#include <cstddef>

namespace astdyn::io::mpc80 {

/// A fixed-width field: first column (0-based) and width.
struct Column {
    std::size_t start;
    std::size_t width;
};

inline constexpr std::size_t LINE_LENGTH = 80;
inline constexpr Column DESIGNATION{0, 12};
inline constexpr Column DATE{15, 17};
inline constexpr Column RIGHT_ASCENSION{32, 12};
inline constexpr Column DECLINATION{44, 12};
inline constexpr Column MAGNITUDE{65, 6};
inline constexpr Column OBSERVATORY{77, 3};

/// First letter of a packed year "K07": century.
struct PackedCentury {
    char letter;
    int first_year;
};
inline constexpr PackedCentury PACKED_CENTURIES[] = {
    {'I', 1800}, {'J', 1900}, {'K', 2000}};

}  // namespace astdyn::io::mpc80

#endif  // ASTDYN_IO_MPC_FORMAT_HPP
