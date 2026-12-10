#include "astdyn/astrometry/WorldMapData.hpp"

#include "world_map/MajorCities.hpp"
#include "world_map/WorldMapParts.hpp"

#include <span>
#include <string_view>

namespace astdyn::astrometry {

namespace {

void append_piece(std::vector<std::string>& paths, std::string_view piece) {
    if (paths.empty() || piece.starts_with(world_map::PATH_START)) {
        paths.emplace_back(piece);
        return;
    }
    paths.back() += piece;
}

std::vector<std::string> joined_paths(
    std::span<const world_map::PathPart> parts) {
    std::vector<std::string> paths;
    for (const auto& part : parts) {
        for (const auto piece : part) {
            append_piece(paths, piece);
        }
    }
    return paths;
}

} // namespace

std::vector<std::string> WorldMapData::get_coastlines() {
    return joined_paths(world_map::COASTLINE_PARTS);
}

std::vector<std::string> WorldMapData::get_borders() {
    return joined_paths(world_map::BORDER_PARTS);
}

std::vector<CityData> WorldMapData::get_major_cities() {
    std::vector<CityData> cities;
    for (const auto& city : world_map::MAJOR_CITIES) {
        cities.push_back(
            {std::string(city.name), city.lat_deg, city.lon_deg});
    }
    return cities;
}

} // namespace astdyn::astrometry
