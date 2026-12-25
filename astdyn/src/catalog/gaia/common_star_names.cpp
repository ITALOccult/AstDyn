#include <astdyn/catalog/gaia/common_star_names.h>
#include <astdyn/catalog/gaia/iau_star_catalog_parser.h>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <iostream>
#include <sstream>

#include "CommonStarNamesTable.hpp"

namespace ioc::gaia {

namespace {

namespace table = star_names;

struct NamedStar {
    uint64_t source_id;
    CrossMatchInfo info;
};

std::string to_lower(const std::string& str) {
    std::string result = str;
    std::transform(result.begin(), result.end(), result.begin(),
                   [](unsigned char c) { return std::tolower(c); });
    return result;
}

std::vector<std::string> comma_fields(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    for (std::string field; std::getline(stream, field, ',');)
        fields.push_back(field);
    return fields;
}

/// One CSV row; nullopt with fewer than seven fields or a bad source_id.
std::optional<NamedStar> parse_line(const std::string& line) {
    const auto fields = comma_fields(line);
    if (fields.size() < table::REQUIRED_FIELDS) return std::nullopt;
    NamedStar star{};
    try {
        star.source_id = std::stoull(fields[table::SOURCE_ID_FIELD]);
    } catch (const std::exception&) {
        return std::nullopt;
    }
    star.info.common_name = fields[table::NAME_FIELD];
    star.info.sao_designation = fields[table::SAO_FIELD];
    star.info.hd_designation = fields[table::HD_FIELD];
    star.info.hip_designation = fields[table::HIP_FIELD];
    star.info.tycho2_designation = fields[table::TYCHO2_FIELD];
    star.info.constellation = fields[table::CONSTELLATION_FIELD];
    if (fields.size() > table::NOTES_FIELD)
        star.info.notes = fields[table::NOTES_FIELD];
    return star;
}

/// The parsed rows of a names file, with a warning for each bad one.
std::vector<NamedStar> read_named_stars(std::istream& file,
                                        const std::string& path) {
    std::vector<NamedStar> stars;
    size_t line_number = 0;
    for (std::string line; std::getline(file, line);) {
        line_number++;
        if (line.empty() || line[0] == '#') continue;
        if (auto star = parse_line(line))
            stars.push_back(std::move(*star));
        else
            std::cerr << "Warning: Could not parse line " << line_number
                      << " in " << path << std::endl;
    }
    return stars;
}

CrossMatchInfo embedded_info(const table::EmbeddedStar& star) {
    CrossMatchInfo info;
    info.common_name = star.name;
    info.sao_designation = star.sao;
    info.hd_designation = star.hd;
    info.hip_designation = star.hip;
    info.tycho2_designation = star.tycho2;
    info.constellation = star.constellation;
    info.notes = star.notes;
    return info;
}

std::optional<uint64_t> find_in(
    const std::unordered_map<std::string, uint64_t>& index,
    const std::string& key) {
    const auto it = index.find(key);
    if (it == index.end()) return std::nullopt;
    return it->second;
}

}  // namespace

void CommonStarNames::NameIndices::clear() {
    name.clear();
    sao.clear();
    hd.clear();
    hip.clear();
    tycho2.clear();
    constellation.clear();
}

void CommonStarNames::NameIndices::add(uint64_t source_id,
                                       const CrossMatchInfo& info) {
    if (!info.common_name.empty()) name[to_lower(info.common_name)] = source_id;
    if (!info.sao_designation.empty()) sao[info.sao_designation] = source_id;
    if (!info.hd_designation.empty()) hd[info.hd_designation] = source_id;
    if (!info.hip_designation.empty()) hip[info.hip_designation] = source_id;
    if (!info.tycho2_designation.empty())
        tycho2[info.tycho2_designation] = source_id;
    if (!info.constellation.empty())
        constellation[to_lower(info.constellation)].push_back(source_id);
}

bool CommonStarNames::loadDatabase(const std::string& database_path) {
    std::ifstream file(database_path);
    if (!file.is_open()) {
        std::cerr << "Could not open star names database: " << database_path
                  << std::endl;
        return false;
    }
    source_id_to_info_.clear();
    indices_.clear();
    const auto stars = read_named_stars(file, database_path);
    for (const auto& star : stars) {
        source_id_to_info_[star.source_id] = star.info;
        addToIndices(star.source_id, star.info);
    }
    std::cout << "Loaded " << stars.size() << " star names from "
              << database_path << std::endl;
    return !stars.empty();
}

bool CommonStarNames::loadDefaultDatabase() {
    source_id_to_info_.clear();
    indices_.clear();
    for (const auto& star : table::EMBEDDED_STARS) {
        const CrossMatchInfo info = embedded_info(star);
        source_id_to_info_[star.source_id] = info;
        addToIndices(star.source_id, info);
    }
    std::cout << "Loaded " << source_id_to_info_.size()
              << " stars from embedded database" << std::endl;
    return !source_id_to_info_.empty();
}

std::optional<CrossMatchInfo> CommonStarIndex::getCrossMatch(
    uint64_t source_id) const {
    const auto it = source_id_to_info_.find(source_id);
    if (it == source_id_to_info_.end()) return std::nullopt;
    return it->second;
}

std::optional<uint64_t> CommonStarLookup::findByName(
    const std::string& name) const {
    return find_in(indices_.name, to_lower(name));
}

std::optional<uint64_t> CommonStarLookup::findBySAO(
    const std::string& sao_number) const {
    return find_in(indices_.sao, sao_number);
}

std::optional<uint64_t> CommonStarLookup::findByHD(
    const std::string& hd_number) const {
    return find_in(indices_.hd, hd_number);
}

std::optional<uint64_t> CommonStarLookup::findByHipparcos(
    const std::string& hip_number) const {
    return find_in(indices_.hip, hip_number);
}

std::optional<uint64_t> CommonStarLookup::findByTycho2(
    const std::string& tycho2_id) const {
    return find_in(indices_.tycho2, tycho2_id);
}

std::vector<uint64_t> CommonStarIndex::getConstellationStars(
    const std::string& constellation) const {
    const auto it = indices_.constellation.find(to_lower(constellation));
    if (it == indices_.constellation.end()) return {};
    return it->second;
}

/// Names in their original case, sorted.
std::vector<std::string> CommonStarIndex::getAllNames() const {
    std::vector<std::string> names;
    names.reserve(indices_.name.size());
    for (const auto& [name, source_id] : indices_.name) {
        const auto info_it = source_id_to_info_.find(source_id);
        if (info_it != source_id_to_info_.end())
            names.push_back(info_it->second.common_name);
    }
    std::sort(names.begin(), names.end());
    return names;
}

void CommonStarIndex::addToIndices(uint64_t source_id,
                                   const CrossMatchInfo& info) {
    indices_.add(source_id, info);
}

}  // namespace ioc::gaia
