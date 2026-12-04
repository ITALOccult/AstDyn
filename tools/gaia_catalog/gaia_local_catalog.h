/**
 * @file gaia_local_catalog.h
 * @brief Reader for the local Gaia DR3 binary catalog built by
 *        build_gaia_catalog.py (format_version = 1).
 *
 * Catalog layout on disk:
 *   <data_dir>/catalog.index   TSV index: tile, file, n_records, g_min, g_max,
 *                              ra_center_deg, dec_center_deg, radius_deg
 *   <data_dir>/tiles/tile_XXX.bin   64-byte fixed-width records
 *
 * Record layout (little-endian, 64 bytes):
 *   int64  source_id
 *   double ra_deg
 *   double dec_deg
 *   float  parallax_mas
 *   float  pmra_mas_yr
 *   float  pmdec_mas_yr
 *   float  radial_velocity_kms
 *   float  phot_g_mean_mag
 *   float  phot_bp_mean_mag
 *   float  phot_rp_mean_mag
 *   float  ruwe
 *   float  astrometric_excess_noise
 *   int32  astrometric_n_good_obs_al
 *
 * Tile scheme: HEALPix NESTED level 3 (nside=8, 768 tiles);
 *              tile = source_id >> 53.
 */

#ifndef GAIA_LOCAL_CATALOG_H
#define GAIA_LOCAL_CATALOG_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#if defined(_MSC_VER)
#pragma pack(push, 1)
#endif
struct GaiaLocalRecord {
    int64_t source_id;
    double ra_deg;
    double dec_deg;
    float parallax_mas;
    float pmra_mas_yr;
    float pmdec_mas_yr;
    float radial_velocity_kms;
    float phot_g_mean_mag;
    float phot_bp_mean_mag;
    float phot_rp_mean_mag;
    float ruwe;
    float astrometric_excess_noise;
    int32_t astrometric_n_good_obs_al;
}
#if defined(__GNUC__) || defined(__clang__)
__attribute__((packed))
#endif
;
#if defined(_MSC_VER)
#pragma pack(pop)
#endif

static_assert(sizeof(GaiaLocalRecord) == 64, "GaiaLocalRecord must be 64 bytes");

namespace gaia_local_catalog {

inline double radians(double deg) { return deg * 0.017453292519943295; }
inline double degrees(double rad) { return rad * 57.29577951308232; }

/**
 * @brief Angular separation between two points on the sphere (haversine).
 */
inline double angular_separation_deg(double ra1, double dec1, double ra2, double dec2) {
    double r1 = radians(ra1), d1 = radians(dec1);
    double r2 = radians(ra2), d2 = radians(dec2);
    double sin_dlat = std::sin((d2 - d1) / 2.0);
    double sin_dlon = std::sin((r2 - r1) / 2.0);
    double h = sin_dlat * sin_dlat + std::cos(d1) * std::cos(d2) * sin_dlon * sin_dlon;
    if (h > 1.0) h = 1.0;
    return degrees(2.0 * std::asin(std::sqrt(h)));
}

struct TileInfo {
    int tile = 0;
    std::string file;
    int64_t n_records = 0;
    float g_min = 99.0f;
    float g_max = 0.0f;
    double ra_center_deg = 0.0;
    double dec_center_deg = 0.0;
    double radius_deg = 10.0;
};

struct QueryResult {
    GaiaLocalRecord record;
    double separation_arcsec = 0.0;
};

/**
 * @brief Read-only access to a local Gaia DR3 catalog.
 */
class GaiaLocalCatalog {
public:
    GaiaLocalCatalog() = default;

    /**
     * @brief Open a catalog directory (reads catalog.index).
     */
    bool open(const std::string& data_dir) {
        data_dir_ = data_dir;
        std::ifstream in(data_dir + "/catalog.index");
        if (!in) return false;
        tiles_.clear();
        std::string line;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            if (line.rfind("tile\t", 0) == 0) continue;  // header
            std::istringstream ss(line);
            TileInfo t;
            std::string tok;
            auto next = [&]() -> std::string {
                std::getline(ss, tok, '\t');
                return tok;
            };
            t.tile = std::stoi(next());
            t.file = next();
            t.n_records = std::stoll(next());
            t.g_min = std::stof(next());
            t.g_max = std::stof(next());
            t.ra_center_deg = std::stod(next());
            t.dec_center_deg = std::stod(next());
            t.radius_deg = std::stod(next());
            tiles_.push_back(t);
        }
        return !tiles_.empty();
    }

    bool isOpen() const { return !tiles_.empty(); }

    const std::vector<TileInfo>& tiles() const { return tiles_; }

    /**
     * @brief Cone query: all sources within `radius_deg` of (ra_deg, dec_deg),
     *        limited to G magnitude <= max_mag.
     * @return results sorted by angular separation (ascending).
     */
    std::vector<QueryResult> queryCone(double ra_deg, double dec_deg,
                                       double radius_deg, double max_mag = 99.0) {
        std::vector<QueryResult> results;
        for (const auto& t : tiles_) {
            double tile_sep = angular_separation_deg(ra_deg, dec_deg,
                                                     t.ra_center_deg, t.dec_center_deg);
            if (tile_sep > t.radius_deg + radius_deg) continue;
            scanTile(t, ra_deg, dec_deg, radius_deg, max_mag, results);
        }
        std::sort(results.begin(), results.end(),
                  [](const QueryResult& a, const QueryResult& b) {
                      return a.separation_arcsec < b.separation_arcsec;
                  });
        return results;
    }

    /**
     * @brief Fetch a single source by source_id (reads the relevant tile).
     */
    bool querySource(int64_t source_id, GaiaLocalRecord& out) {
        int tile = static_cast<int>(source_id >> 53);
        const TileInfo* t = nullptr;
        for (const auto& ti : tiles_) {
            if (ti.tile == tile) { t = &ti; break; }
        }
        if (!t) return false;
        std::ifstream in(data_dir_ + "/" + t->file, std::ios::binary);
        if (!in) return false;
        GaiaLocalRecord rec;
        while (in.read(reinterpret_cast<char*>(&rec), sizeof(rec))) {
            if (rec.source_id == source_id) { out = rec; return true; }
        }
        return false;
    }

private:
    void scanTile(const TileInfo& t, double ra_deg, double dec_deg,
                  double radius_deg, double max_mag, std::vector<QueryResult>& out) {
        std::ifstream in(data_dir_ + "/" + t.file, std::ios::binary);
        if (!in) return;
        GaiaLocalRecord rec;
        while (in.read(reinterpret_cast<char*>(&rec), sizeof(rec))) {
            if (rec.phot_g_mean_mag > max_mag) continue;
            double sep = angular_separation_deg(ra_deg, dec_deg, rec.ra_deg, rec.dec_deg);
            if (sep <= radius_deg) {
                out.push_back({rec, sep * 3600.0});
            }
        }
    }

    std::string data_dir_;
    std::vector<TileInfo> tiles_;
};

}  // namespace gaia_local_catalog

#endif  // GAIA_LOCAL_CATALOG_H
