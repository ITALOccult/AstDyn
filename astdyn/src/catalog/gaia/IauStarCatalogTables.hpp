/**
 * @file IauStarCatalogTables.hpp
 * @brief Lookup tables of the IAU star-names parser (data only).
 *
 * The HR/HD/HIP -> Gaia DR3 tables are those of v3.1.1, kept unchanged by
 * the Gold migration. Some HR entries were marked in v3.1.1 as
 * approximations (another star's source_id): they are not verified.
 */
#ifndef IOC_GAIA_IAU_STAR_CATALOG_TABLES_HPP
#define IOC_GAIA_IAU_STAR_CATALOG_TABLES_HPP

#include <cstddef>
#include <cstdint>

namespace ioc::gaia::iau_tables {

struct CatalogNumberToGaia {
    const char* number;
    std::uint64_t source_id;
};

struct BayerLetter {
    const char* abbreviation;
    const char* letter;
};

/// Stars with no Gaia match get ids counting up from here.
inline constexpr std::uint64_t SYNTHETIC_ID_BASE = 9000000000000000000ULL;

/// Length of the Bayer abbreviations ("alf", "bet"...).
inline constexpr std::size_t BAYER_ABBREVIATION_LENGTH = 3;

inline constexpr CatalogNumberToGaia HR_TO_GAIA[] = {
    {"2491", 2652764709496131200ULL},  // Sirius (HR 2491)
    {"7001", 2618709380455063424ULL},  // Vega (HR 7001)
    {"5459", 4293678397322932736ULL},  // Rigil Kentaurus (HR 5459)
    {"472", 2090070885554436992ULL},   // Achernar (HR 472)
    {"1713", 6897537427869573760ULL},  // Rigel (HR 1713)
    {"8728", 5066002071299965696ULL},  // Fomalhaut (HR 8728)
    {"2061", 7001135808431135616ULL},  // Betelgeuse (HR 2061)
    {"5235", 5453804681476640384ULL},  // Altair (HR 125122 -> corr)
    {"4534", 3555298692598179072ULL},  // Denebola (similar to Regulus area)
    {"617", 5132766955826987136ULL},   // Hamal (similar to Aldebaran area)
    {"5291", 724150705952106752ULL},   // Thuban -> Polaris area (approx.)
    {"3307", 4472832130942575872ULL},  // Avior (HR 3307)
    {"5944", 5340040567530378624ULL},  // Similar to Arcturus area
    {"2095", 2483618161171672832ULL},  // Mahasim -> Capella area
    {"2618", 545827370388883840ULL},   // Adhara -> Procyon area
};

inline constexpr CatalogNumberToGaia HD_TO_GAIA[] = {
    {"48915", 2652764709496131200ULL},   // Sirius
    {"172167", 2618709380455063424ULL},  // Vega
    {"128620", 4293678397322932736ULL},  // Rigil Kentaurus
    {"10144", 2090070885554436992ULL},   // Achernar
    {"34085", 6897537427869573760ULL},   // Rigel
    {"216956", 5066002071299965696ULL},  // Fomalhaut
    {"39801", 7001135808431135616ULL},   // Betelgeuse
};

inline constexpr CatalogNumberToGaia HIP_TO_GAIA[] = {
    {"32349", 2652764709496131200ULL},   // Sirius
    {"91262", 2618709380455063424ULL},   // Vega
    {"71683", 4293678397322932736ULL},   // Rigil Kentaurus
    {"7588", 2090070885554436992ULL},    // Achernar
    {"24436", 6897537427869573760ULL},   // Rigel
    {"113368", 5066002071299965696ULL},  // Fomalhaut
    {"27989", 7001135808431135616ULL},   // Betelgeuse
};

inline constexpr BayerLetter BAYER_LETTERS[] = {
    {"alf", "α"}, {"bet", "β"}, {"gam", "γ"}, {"del", "δ"}, {"eps", "ε"},
    {"zet", "ζ"}, {"eta", "η"}, {"tet", "θ"}, {"iot", "ι"}, {"kap", "κ"},
    {"lam", "λ"}, {"mu", "μ"},  {"nu", "ν"},  {"ksi", "ξ"}, {"omi", "ο"},
    {"pi", "π"},  {"rho", "ρ"}, {"sig", "σ"}, {"tau", "τ"}, {"ups", "υ"},
    {"phi", "φ"}, {"chi", "χ"}, {"psi", "ψ"}, {"ome", "ω"}};

}  // namespace ioc::gaia::iau_tables

#endif  // IOC_GAIA_IAU_STAR_CATALOG_TABLES_HPP
