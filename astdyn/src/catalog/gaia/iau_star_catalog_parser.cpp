#include <astdyn/catalog/gaia/iau_star_catalog_parser.h>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <iostream>
#include <optional>
#include <regex>
#include <sstream>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "IauDesignations.hpp"
#include "IauJsonText.hpp"

namespace ioc::gaia {

namespace {

using namespace iau_parsing;
using CatalogStats = IAUStarCatalogParser::CatalogStats;

constexpr std::string_view HR_PREFIX = "HR ";

struct IauStar {
    uint64_t source_id;
    CrossMatchInfo cross_match;
};

/// The field's value, empty when missing or "_".
std::string catalog_number(Fields& fields, const std::string& key) {
    const std::string& value = fields[key];
    return value.empty() || value == "_" ? std::string() : value;
}

CatalogNumbers catalog_numbers(Fields& fields, const std::string& designation,
                               CatalogStats& stats) {
    CatalogNumbers numbers;
    if (designation.find(HR_PREFIX) == 0) {
        numbers.hr = designation.substr(HR_PREFIX.size());
        stats.stars_with_hr++;
    }
    numbers.hd = catalog_number(fields, "HD");
    if (!numbers.hd.empty()) stats.stars_with_hd++;
    numbers.hip = catalog_number(fields, "HIP");
    if (!numbers.hip.empty()) stats.stars_with_hip++;
    return numbers;
}

void add_flamsteed_and_bayer(CrossMatchInfo& cross_match,
                             const std::string& id_field, CatalogStats& stats) {
    const std::string& constellation = cross_match.constellation;
    const std::string flamsteed =
        flamsteed_designation(id_field, constellation);
    const std::string bayer = bayer_designation(id_field, constellation);
    if (!flamsteed.empty()) {
        stats.stars_with_flamsteed++;
        cross_match.flamsteed_designation = flamsteed;
        cross_match.has_flamsteed = true;
        append_note(cross_match.notes, "Flamsteed: " + flamsteed);
    }
    if (!bayer.empty()) {
        stats.stars_with_bayer++;
        cross_match.bayer_designation = bayer;
        cross_match.has_bayer = true;
        append_note(cross_match.notes, "Bayer: " + bayer);
    }
}

CrossMatchInfo cross_match_of(Fields& fields, const CatalogNumbers& numbers,
                              CatalogStats& stats) {
    CrossMatchInfo cross_match;
    cross_match.common_name = fields["Name/ASCII"];
    cross_match.constellation = fields["Con"];
    cross_match.sao_designation = "";  // not in the IAU catalog
    cross_match.hd_designation = numbers.hd;
    cross_match.hip_designation = numbers.hip;
    add_flamsteed_and_bayer(cross_match, fields["ID"], stats);
    return cross_match;
}

/// Designations that are not HD, HR or HIP are mostly exoplanet hosts.
bool is_exoplanet_host(const std::string& designation) {
    return designation.find("HD ") != 0 && designation.find("HR ") != 0 &&
           designation.find("HIP ") != 0;
}

/// A named star of the catalog; nullopt for entries without a name.
std::optional<IauStar> parse_star(const std::string& json_star,
                                  CatalogStats& stats) {
    Fields fields = json_fields(json_star);
    if (fields["Name/ASCII"].empty()) return std::nullopt;
    const std::string designation = fields["Designation"];
    const CatalogNumbers numbers = catalog_numbers(fields, designation, stats);
    IauStar star{gaia_or_synthetic_id(numbers),
                 cross_match_of(fields, numbers, stats)};
    if (is_exoplanet_host(designation)) {
        stats.exoplanet_host_stars++;
        append_note(star.cross_match.notes, "Exoplanet host");
    }
    stats.stars_with_proper_names++;
    return star;
}

void add_star(CommonStarNames& star_names, const IauStar& star) {
    // The names database has no insertion API: the parser writes its map.
    auto& source_id_to_info =
        const_cast<std::unordered_map<uint64_t, CrossMatchInfo>&>(
            star_names.getSourceIdMap());
    source_id_to_info[star.source_id] = star.cross_match;
    star_names.addToIndices(star.source_id, star.cross_match);
}

/// The JSON array of the catalog; reports a file that has none.
std::optional<std::string> catalog_array_text(std::istream& file) {
    auto array_text = json_array_text(file);
    if (!array_text)
        std::cerr << "Invalid JSON format in IAU catalog" << std::endl;
    return array_text;
}

void print_load_report(size_t loaded_count, const CatalogStats& stats) {
    std::cout << "Loaded " << loaded_count << " stars from IAU catalog"
              << std::endl;
    std::cout << "Statistics:" << std::endl;
    std::cout << "  - Stars with HR numbers: " << stats.stars_with_hr
              << std::endl;
    std::cout << "  - Stars with HD numbers: " << stats.stars_with_hd
              << std::endl;
    std::cout << "  - Stars with HIP numbers: " << stats.stars_with_hip
              << std::endl;
    std::cout << "  - Stars with Flamsteed numbers: "
              << stats.stars_with_flamsteed << std::endl;
    std::cout << "  - Stars with Bayer designations: " << stats.stars_with_bayer
              << std::endl;
    std::cout << "  - Stars with proper names: "
              << stats.stars_with_proper_names << std::endl;
}

}  // namespace

size_t IAUStarCatalogParser::loaded_stars_count_ = 0;
IAUStarCatalogParser::CatalogStats IAUStarCatalogParser::catalog_stats_;

bool IAUStarCatalogParser::loadFromJSON(const std::string& json_file_path,
                                        CommonStarNames& star_names) {
    std::ifstream file(json_file_path);
    if (!file.is_open()) {
        std::cerr << "Could not open IAU catalog: " << json_file_path
                  << std::endl;
        return false;
    }
    star_names = CommonStarNames();
    loaded_stars_count_ = 0;
    catalog_stats_ = CatalogStats();
    const auto array_text = catalog_array_text(file);
    if (!array_text) return false;
    for (const auto& object : json_objects(*array_text)) {
        if (const auto star = parse_star(object, catalog_stats_)) {
            add_star(star_names, *star);
            catalog_stats_.total_stars = ++loaded_stars_count_;
        }
    }
    print_load_report(loaded_stars_count_, catalog_stats_);
    return loaded_stars_count_ > 0;
}

}  // namespace ioc::gaia
