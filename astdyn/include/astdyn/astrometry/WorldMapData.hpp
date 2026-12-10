#ifndef ASTDYN_ASTROMETRY_WORLD_MAP_DATA_HPP
#define ASTDYN_ASTROMETRY_WORLD_MAP_DATA_HPP

#include <string>
#include <vector>

namespace astdyn::astrometry {

/// A city drawn on the world map, with latitude and longitude in degrees.
struct CityData {
    std::string name;
    double lat;
    double lon;
};

/// Low-resolution world map used to draw occultation paths: coastlines
/// and borders as SVG paths in degrees of longitude (x) and latitude (y).
struct WorldMapData {
    /// Coastline paths, one SVG path per closed outline.
    static std::vector<std::string> get_coastlines();

    /// National border paths, one SVG path per outline.
    static std::vector<std::string> get_borders();

    /// Major cities to label on the map.
    static std::vector<CityData> get_major_cities();
};

} // namespace astdyn::astrometry

#endif // ASTDYN_ASTROMETRY_WORLD_MAP_DATA_HPP
