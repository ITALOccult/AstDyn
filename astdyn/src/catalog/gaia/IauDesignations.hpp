/**
 * @file IauDesignations.hpp
 * @brief Gaia ids and Flamsteed/Bayer designations of IAU-named stars.
 */
#ifndef IOC_GAIA_IAU_DESIGNATIONS_HPP
#define IOC_GAIA_IAU_DESIGNATIONS_HPP

#include <cstdint>
#include <string>

namespace ioc::gaia::iau_parsing {

/// HR, HD and HIP numbers of a star; empty when unknown.
struct CatalogNumbers {
    std::string hr;
    std::string hd;
    std::string hip;
};

/// Gaia id from HR, then HD, then HIP; else the next synthetic id.
uint64_t gaia_or_synthetic_id(const CatalogNumbers& numbers);

/// "61 Cyg" from the ID field "61"; empty when the ID is not a number.
std::string flamsteed_designation(const std::string& id_field,
                                  const std::string& constellation);

/// "α CMa" from "alf", "β02 ..." from "bet02"; empty otherwise.
std::string bayer_designation(const std::string& id_field,
                              const std::string& constellation);

/// Appends a note, separated by "; " from the earlier ones.
void append_note(std::string& notes, const std::string& note);

}  // namespace ioc::gaia::iau_parsing

#endif  // IOC_GAIA_IAU_DESIGNATIONS_HPP
