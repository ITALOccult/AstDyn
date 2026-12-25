#include "IauDesignations.hpp"

#include <cctype>
#include <unordered_map>

#include "IauStarCatalogTables.hpp"
#include "astdyn/core/ProcessWide.hpp"

namespace ioc::gaia::iau_parsing {

namespace {

namespace tables = iau_tables;
using NumberIndex = std::unordered_map<std::string, uint64_t>;

template <std::size_t Size>
NumberIndex number_index(const tables::CatalogNumberToGaia (&table)[Size]) {
    NumberIndex index;
    for (const auto& entry : table)
        index.emplace(entry.number, entry.source_id);
    return index;
}

uint64_t find_gaia(const NumberIndex& index, const std::string& number) {
    if (number.empty()) return 0;
    const auto it = index.find(number);
    return it == index.end() ? 0 : it->second;
}

/// Ids given to the stars that no table links to Gaia.
struct SyntheticIds {
    uint64_t last = tables::SYNTHETIC_ID_BASE;
};

}  // namespace

/// Gaia id from HR, then HD, then HIP; else the next synthetic id.
uint64_t gaia_or_synthetic_id(const CatalogNumbers& numbers) {
    static const NumberIndex hr_index = number_index(tables::HR_TO_GAIA);
    static const NumberIndex hd_index = number_index(tables::HD_TO_GAIA);
    static const NumberIndex hip_index = number_index(tables::HIP_TO_GAIA);

    if (const uint64_t id = find_gaia(hr_index, numbers.hr)) return id;
    if (const uint64_t id = find_gaia(hd_index, numbers.hd)) return id;
    if (const uint64_t id = find_gaia(hip_index, numbers.hip)) return id;
    return ++astdyn::core::process_wide<SyntheticIds>().last;
}

std::string flamsteed_designation(const std::string& id_field,
                                  const std::string& constellation) {
    if (id_field.empty() || id_field == "_" || !std::isdigit(id_field[0]))
        return "";
    std::string number;
    for (const char c : id_field) {
        if (!std::isdigit(c)) break;
        number += c;
    }
    return number + " " + constellation;
}

std::string bayer_designation(const std::string& id_field,
                              const std::string& constellation) {
    static const std::unordered_map<std::string, std::string> letters = [] {
        std::unordered_map<std::string, std::string> map;
        for (const auto& entry : tables::BAYER_LETTERS)
            map.emplace(entry.abbreviation, entry.letter);
        return map;
    }();
    if (id_field.empty() || id_field == "_") return "";
    if (const auto it = letters.find(id_field); it != letters.end())
        return it->second + " " + constellation;
    // Numbered Bayer letters, e.g. "alf01", "bet02".
    const auto length = tables::BAYER_ABBREVIATION_LENGTH;
    if (id_field.length() < length) return "";
    const auto base = letters.find(id_field.substr(0, length));
    if (base == letters.end()) return "";
    return base->second + id_field.substr(length) + " " + constellation;
}

void append_note(std::string& notes, const std::string& note) {
    if (!notes.empty()) notes += "; ";
    notes += note;
}

}  // namespace ioc::gaia::iau_parsing
