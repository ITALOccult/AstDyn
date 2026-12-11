#include "UnifiedStarNames.hpp"

#include <astdyn/catalog/gaia/iau_star_catalog_parser.h>

#include <filesystem>
#include <initializer_list>
#include <iostream>

namespace ioc::gaia::unified {

namespace {

std::string find_existing_path(
    const std::initializer_list<const char*>& candidates) {
    for (const char* candidate : candidates) {
        if (std::filesystem::exists(candidate)) return candidate;
    }
    return {};
}

std::string iau_catalog_path() {
    return find_existing_path(
        {"data/IAU-CSN.json", "external/ioc_gaialib/data/IAU-CSN.json",
         "astdyn/external/ioc_gaialib/data/IAU-CSN.json",
         "astdyn/data/IAU-CSN.json"});
}

std::string common_names_path() {
    return find_existing_path(
        {"data/common_star_names.csv",
         "external/ioc_gaialib/data/common_star_names.csv",
         "astdyn/external/ioc_gaialib/data/common_star_names.csv",
         "astdyn/data/common_star_names.csv"});
}

using Finder = std::optional<uint64_t> (CommonStarNames::*)(
    const std::string&) const;

Finder finder_of(Designation kind) {
    switch (kind) {
        case Designation::SAO:
            return &CommonStarNames::findBySAO;
        case Designation::HD:
            return &CommonStarNames::findByHD;
        case Designation::HIP:
            return &CommonStarNames::findByHipparcos;
        case Designation::TYC:
            return &CommonStarNames::findByTycho2;
        default:
            return &CommonStarNames::findByName;
    }
}

void fill_if_empty(std::string& field, const std::string& value) {
    if (field.empty()) field = value;
}

}  // namespace

const char* designation_key(Designation kind) {
    switch (kind) {
        case Designation::SAO:
            return "SAO";
        case Designation::HD:
            return "HD";
        case Designation::HIP:
            return "HIP";
        case Designation::TYC:
            return "TYC";
        default:
            return "NAME";
    }
}

StarNameIndex::StarNameIndex() {
    try {
        is_loaded_ = load_first_available();
    } catch (const std::exception& error) {
        std::cerr << "Error initializing star names: " << error.what()
                  << std::endl;
    }
}

bool StarNameIndex::load_first_available() {
    const std::string iau_path = iau_catalog_path();
    if (!iau_path.empty() &&
        IAUStarCatalogParser::loadFromJSON(iau_path, names_)) {
        std::cout << "Loaded star names from official IAU catalog" << std::endl;
        return true;
    }
    const std::string csv_path = common_names_path();
    if (!csv_path.empty() && names_.loadDatabase(csv_path)) {
        std::cout << "Loaded star names from custom CSV file" << std::endl;
        return true;
    }
    if (names_.loadDefaultDatabase()) {
        std::cout << "Loaded star names from embedded database" << std::endl;
        return true;
    }
    std::cerr << "Warning: Could not load star names database" << std::endl;
    return false;
}

bool StarNameIndex::is_loaded() const { return is_loaded_; }

std::optional<uint64_t> StarNameIndex::source_id_of(
    Designation kind, const std::string& text) const {
    return (names_.*finder_of(kind))(text);
}

void StarNameIndex::complete_designations(GaiaStar& star,
                                          uint64_t source_id) const {
    if (!is_loaded_ || !star.common_name.empty()) return;
    auto cross_match = names_.getCrossMatch(source_id);
    if (!cross_match) return;
    fill_if_empty(star.sao_designation, cross_match->sao_designation);
    fill_if_empty(star.hd_designation, cross_match->hd_designation);
    fill_if_empty(star.hip_designation, cross_match->hip_designation);
    fill_if_empty(star.tycho2_designation, cross_match->tycho2_designation);
    fill_if_empty(star.common_name, cross_match->common_name);
}

}  // namespace ioc::gaia::unified
