/**
 * @file CommonStarNamesTable.hpp
 * @brief Columns of the star-names CSV and the embedded table of famous
 *        stars (data only).
 *
 * The embedded values are those of v3.1.1, kept unchanged by the Gold
 * migration; they have not been checked against Gaia DR3 (Pollux and
 * Castor share one source_id).
 */
#ifndef IOC_GAIA_COMMON_STAR_NAMES_TABLE_HPP
#define IOC_GAIA_COMMON_STAR_NAMES_TABLE_HPP

#include <cstddef>
#include <cstdint>

namespace ioc::gaia::star_names {

/// source_id,name,sao,hd,hip,tycho2,constellation[,notes]
inline constexpr std::size_t SOURCE_ID_FIELD = 0;
inline constexpr std::size_t NAME_FIELD = 1;
inline constexpr std::size_t SAO_FIELD = 2;
inline constexpr std::size_t HD_FIELD = 3;
inline constexpr std::size_t HIP_FIELD = 4;
inline constexpr std::size_t TYCHO2_FIELD = 5;
inline constexpr std::size_t CONSTELLATION_FIELD = 6;
inline constexpr std::size_t NOTES_FIELD = 7;
inline constexpr std::size_t REQUIRED_FIELDS = NOTES_FIELD;

/// Names of an embedded star in the catalogues.
struct EmbeddedDesignations {
    std::uint64_t source_id;
    const char* name;
    const char* sao;
    const char* hd;
    const char* hip;
    const char* tycho2;
};

struct EmbeddedStar : EmbeddedDesignations {
    const char* constellation;
    const char* notes;
};

/// Brightest and most famous stars, in loading order.
inline constexpr EmbeddedStar EMBEDDED_STARS[] = {
    // Brightest stars
    {{2652764709496131200ULL, "Sirius", "151881", "48915", "32349",
      "5496-1026-1"},
     "Canis Major",
     "Brightest star in night sky"},
    {{4472832130942575872ULL, "Canopus", "234480", "45348", "30438",
      "8538-2822-1"},
     "Carina",
     "Second brightest star"},
    {{5340040567530378624ULL, "Arcturus", "100944", "124897", "69673",
      "1990-2527-1"},
     "Bootes",
     "Fourth brightest star"},
    {{2618709380455063424ULL, "Vega", "67174", "172167", "91262",
      "3105-2070-1"},
     "Lyra",
     "Fifth brightest star"},
    {{2483618161171672832ULL, "Capella", "40186", "34029", "24608",
      "1897-1116-1"},
     "Auriga",
     "Sixth brightest star"},
    {{6897537427869573760ULL, "Rigel", "131907", "34085", "24436",
      "5331-1752-1"},
     "Orion",
     "Seventh brightest star"},
    {{545827370388883840ULL, "Procyon", "115756", "61421", "37279",
      "187-2184-1"},
     "Canis Minor",
     "Eighth brightest star"},
    {{7001135808431135616ULL, "Betelgeuse", "113271", "39801", "27989",
      "4774-1136-1"},
     "Orion",
     "Variable red supergiant"},
    {{2090070885554436992ULL, "Achernar", "293818", "10144", "7588",
      "9159-684-1"},
     "Eridanus",
     "Flattest known star"},
    {{5453804681476640384ULL, "Altair", "125122", "187642", "97649",
      "1243-2021-1"},
     "Aquila",
     "Twelfth brightest star"},
    {{5132766955826987136ULL, "Aldebaran", "94027", "29139", "21421",
      "1266-1416-1"},
     "Taurus",
     "Bull's eye star"},

    // Famous navigation stars
    {{724150705952106752ULL, "Polaris", "308", "8890", "11767", "4628-237-1"},
     "Ursa Minor",
     "North Star"},
    {{5829642615214967936ULL, "Deneb", "19014", "197345", "102098",
      "3138-3060-1"},
     "Cygnus",
     "Alpha Cygni"},
    {{5533833017897066624ULL, "Spica", "157923", "116658", "65474",
      "6626-1182-1"},
     "Virgo",
     "Blue giant binary"},
    {{4427773526950133504ULL, "Antares", "184415", "148478", "80763",
      "6839-1741-1"},
     "Scorpius",
     "Red supergiant"},
    {{5853498713160606592ULL, "Pollux", "78716", "62509", "37826",
      "1985-460-1"},
     "Gemini",
     "Orange giant"},
    {{3555298692598179072ULL, "Regulus", "78416", "87901", "49669",
      "2467-1066-1"},
     "Leo",
     "Heart of the Lion"},
    {{5066002071299965696ULL, "Fomalhaut", "216956", "216956", "113368",
      "6697-0952-1"},
     "Piscis Austrinus",
     "Autumn star"},

    // Orion constellation
    {{2650825017058833152ULL, "Bellatrix", "112740", "35468", "25336",
      "4774-1848-1"},
     "Orion",
     "Amazon Star"},
    {{2542462002008550784ULL, "Mintaka", "132346", "36486", "26727",
      "4774-1588-1"},
     "Orion",
     "Belt star"},
    {{2444913574403008000ULL, "Alnilam", "132223", "37128", "26311",
      "4774-1160-1"},
     "Orion",
     "Belt star"},
    {{2539905936987806720ULL, "Alnitak", "132301", "37742", "26727",
      "4774-1659-1"},
     "Orion",
     "Belt star"},

    // Multiple star systems
    {{4293678397322932736ULL, "Rigil Kentaurus", "252838", "128620", "71683",
      "8470-819-1"},
     "Centaurus",
     "Alpha Centauri A"},
    {{5853498713160606592ULL, "Castor", "77984", "60179", "36850",
      "1985-456-1"},
     "Gemini",
     "Six-star system"}};

}  // namespace ioc::gaia::star_names

#endif  // IOC_GAIA_COMMON_STAR_NAMES_TABLE_HPP
