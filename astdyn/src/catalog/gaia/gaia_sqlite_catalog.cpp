#include <astdyn/catalog/gaia/gaia_sqlite_catalog.h>
#include <sqlite3.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "GaiaSqliteConstants.hpp"

namespace ioc::gaia {

namespace {

namespace layout = sqlite_layout;

/// Which RA range the box covers: the R*Tree query differs for each.
enum class RaCoverage { Interval, Wrapping, FullCircle };

/// R*Tree search box of a cone, in degrees.
struct ConeBox {
    double min_ra;
    double max_ra;
    double min_dec;
    double max_dec;
    RaCoverage coverage;
};

/// Centre and radius of a cone, in degrees.
struct Cone {
    double ra;
    double dec;
    double radius;
};

// The RA half-width grows as 1/cos(dec): near the poles it explodes and the
// query would scan the whole catalog (minutes for one star). It is capped at
// 180 degrees; beyond that only the declination is filtered.
ConeBox cone_box(const Cone& cone) {
    const double cos_dec = std::max(
        std::cos(cone.dec * M_PI / layout::HALF_TURN_DEG), layout::MIN_COS_DEC);
    const double half_ra =
        std::min(cone.radius / cos_dec, layout::HALF_TURN_DEG);
    const double pad = layout::RTREE_PAD_DEG;
    ConeBox box{cone.ra - half_ra - pad, cone.ra + half_ra + pad,
                std::max(cone.dec - cone.radius - pad, -layout::POLE_DEC_DEG),
                std::min(cone.dec + cone.radius + pad, layout::POLE_DEC_DEG),
                RaCoverage::Interval};
    const bool is_full_circle = half_ra >= layout::HALF_TURN_DEG;
    if (is_full_circle)
        box.coverage = RaCoverage::FullCircle;
    else if (box.min_ra < 0.0 || box.max_ra > layout::FULL_TURN_DEG)
        box.coverage = RaCoverage::Wrapping;
    if (box.min_ra < 0.0) box.min_ra += layout::FULL_TURN_DEG;
    if (box.max_ra > layout::FULL_TURN_DEG) box.max_ra -= layout::FULL_TURN_DEG;
    return box;
}

// Polar search: the RA covers the sky, so the R*Tree scans the whole
// declination band. The band is rounded to half a degree and cached: the
// next segments of the same corridor reuse it and filter in memory.
void round_to_polar_band(ConeBox& box) {
    const double step = layout::POLAR_BAND_STEP_DEG;
    box.min_dec =
        std::max(std::floor(box.min_dec / step) * step, -layout::POLE_DEC_DEG);
    box.max_dec =
        std::min(std::ceil(box.max_dec / step) * step, layout::POLE_DEC_DEG);
}

// The R*Tree is queried by overlap (x1 <= qx2 AND x2 >= qx1): this uses the
// index and keeps the cells that straddle the edge.
const char* box_sql(RaCoverage coverage) {
    switch (coverage) {
        case RaCoverage::FullCircle:
            return "SELECT s.* FROM stars_spatial sp CROSS JOIN stars s ON "
                   "s.sid = sp.id WHERE sp.min_dec >= ? AND sp.max_dec <= ? "
                   "AND s.mag <= ? LIMIT 100000";
        case RaCoverage::Wrapping:
            return "SELECT s.* FROM stars_spatial sp CROSS JOIN stars s ON "
                   "s.sid = sp.id WHERE ((sp.min_ra >= ? AND sp.max_ra <= "
                   "360) OR (sp.min_ra >= 0 AND sp.max_ra <= ?)) AND "
                   "sp.min_dec >= ? AND sp.max_dec <= ? AND s.mag <= ? LIMIT "
                   "100000";
        case RaCoverage::Interval:
            break;
    }
    return "SELECT s.* FROM stars_spatial sp CROSS JOIN stars s ON s.sid = "
           "sp.id WHERE sp.min_ra >= ? AND sp.max_ra <= ? AND sp.min_dec >= ? "
           "AND sp.max_dec <= ? AND s.mag <= ? LIMIT 100000";
}

std::vector<double> box_bindings(const ConeBox& box, double max_mag) {
    if (box.coverage == RaCoverage::FullCircle)
        return {box.min_dec, box.max_dec, max_mag};
    return {box.min_ra, box.max_ra, box.min_dec, box.max_dec, max_mag};
}

std::string designation(sqlite3_stmt* stmt, int column,
                        const std::string& prefix) {
    const int number = sqlite3_column_int(stmt, column);
    return number > 0 ? prefix + std::to_string(number) : std::string();
}

GaiaStar rowToStar(sqlite3_stmt* stmt) {
    GaiaStar star;
    star.source_id = sqlite3_column_int64(stmt, layout::SOURCE_ID_COLUMN);
    star.ra = sqlite3_column_double(stmt, layout::RA_COLUMN);
    star.dec = sqlite3_column_double(stmt, layout::DEC_COLUMN);
    star.pmra = sqlite3_column_double(stmt, layout::PMRA_COLUMN);
    star.pmdec = sqlite3_column_double(stmt, layout::PMDEC_COLUMN);
    star.parallax = sqlite3_column_double(stmt, layout::PARALLAX_COLUMN);
    star.phot_g_mean_mag =
        sqlite3_column_double(stmt, layout::MAGNITUDE_COLUMN);
    star.ruwe = sqlite3_column_double(stmt, layout::RUWE_COLUMN);
    const auto* name = reinterpret_cast<const char*>(
        sqlite3_column_text(stmt, layout::NAME_COLUMN));
    if (name) star.common_name = name;
    star.hd_designation = designation(stmt, layout::HD_COLUMN, "HD ");
    star.hip_designation = designation(stmt, layout::HIP_COLUMN, "");
    star.sao_designation = designation(stmt, layout::SAO_COLUMN, "SAO ");
    return star;
}

/// Stars of the box closer than the radius to the centre; nullopt when the
/// query cannot be prepared.
std::optional<std::vector<GaiaStar>> stars_in_box(sqlite3* db,
                                                  const ConeBox& box,
                                                  double max_mag,
                                                  const Cone& cone) {
    sqlite3_stmt* stmt = nullptr;
    if (sqlite3_prepare_v2(db, box_sql(box.coverage), -1, &stmt, nullptr) !=
        SQLITE_OK)
        return std::nullopt;
    int index = 1;
    for (const double value : box_bindings(box, max_mag))
        sqlite3_bind_double(stmt, index++, value);
    std::vector<GaiaStar> stars;
    while (sqlite3_step(stmt) == SQLITE_ROW) {
        GaiaStar star = rowToStar(stmt);
        if (angularDistance({cone.ra, cone.dec}, {star.ra, star.dec}) <=
            cone.radius)
            stars.push_back(star);
    }
    sqlite3_finalize(stmt);
    return stars;
}

std::vector<GaiaStar> stars_within(const std::vector<GaiaStar>& stars,
                                   const Cone& cone) {
    std::vector<GaiaStar> near;
    for (const auto& star : stars)
        if (angularDistance({cone.ra, cone.dec}, {star.ra, star.dec}) <=
            cone.radius)
            near.push_back(star);
    return near;
}

/// The first row of a prepared single-star query, which it finalizes.
std::optional<GaiaStar> first_star(sqlite3_stmt* stmt) {
    std::optional<GaiaStar> result;
    if (sqlite3_step(stmt) == SQLITE_ROW) result = rowToStar(stmt);
    sqlite3_finalize(stmt);
    return result;
}

std::optional<std::string> designation_column(const std::string& catalog) {
    if (catalog == "SAO") return "sao";
    if (catalog == "HD") return "hd";
    if (catalog == "HIP") return "hip";
    if (catalog == "NAME") return "name";
    return std::nullopt;
}

/// Binds a name, or the number after the last space ("HD 1234" -> 1234).
bool bind_designation(sqlite3_stmt* stmt, const std::string& catalog,
                      const std::string& designation) {
    if (catalog == "NAME") {
        sqlite3_bind_text(stmt, 1, designation.c_str(), -1, SQLITE_TRANSIENT);
        return true;
    }
    const size_t last_space = designation.find_last_of(' ');
    const std::string numeric = last_space == std::string::npos
                                    ? designation
                                    : designation.substr(last_space + 1);
    try {
        sqlite3_bind_int(stmt, 1, std::stoi(numeric));
        return true;
    } catch (const std::exception&) {
        return false;  // not a number: no star has that designation
    }
}

}  // namespace

GaiaSqliteCatalog::GaiaSqliteCatalog(const std::string& db_path)
    : db_path_(db_path) {
    openDatabase();
}

GaiaSqliteCatalog::~GaiaSqliteCatalog() { closeDatabase(); }

void GaiaSqliteCatalog::openDatabase() {
    int rc =
        sqlite3_open_v2(db_path_.c_str(), &db_, SQLITE_OPEN_READONLY, nullptr);
    if (rc != SQLITE_OK) {
        std::string error = sqlite3_errmsg(db_);
        closeDatabase();
        throw std::runtime_error("Failed to open Gaia SQLite database: " +
                                 error);
    }
}

void GaiaSqliteCatalog::closeDatabase() {
    if (db_) {
        sqlite3_close(db_);
        db_ = nullptr;
    }
}

std::vector<GaiaStar> GaiaSqliteCatalog::queryCone(double ra, double dec,
                                                   double radius,
                                                   double max_mag) {
    if (!db_ || radius <= 0.0) return {};
    const Cone cone{ra, dec, radius};
    ConeBox box = cone_box(cone);
    const bool is_polar = box.coverage == RaCoverage::FullCircle;
    if (is_polar) {
        round_to_polar_band(box);
        if (const auto* band =
                cachedPolarBand(box.min_dec, box.max_dec, max_mag))
            return stars_within(*band, cone);
    }
    auto stars = stars_in_box(db_, box, max_mag, cone);
    if (!stars) return {};
    if (is_polar)
        band_cache_ = {true, box.min_dec, box.max_dec, max_mag, *stars};
    return *stars;
}

const std::vector<GaiaStar>* GaiaSqliteCatalog::cachedPolarBand(
    double dec_min, double dec_max, double max_mag) const {
    const bool is_same_band =
        band_cache_.valid && band_cache_.dec_min == dec_min &&
        band_cache_.dec_max == dec_max && band_cache_.max_mag == max_mag;
    return is_same_band ? &band_cache_.stars : nullptr;
}

std::optional<GaiaStar> GaiaSqliteCatalog::queryBySourceId(uint64_t source_id) {
    if (!db_) return std::nullopt;
    sqlite3_stmt* stmt = nullptr;
    if (sqlite3_prepare_v2(db_, "SELECT * FROM stars WHERE sid = ?", -1, &stmt,
                           nullptr) != SQLITE_OK)
        return std::nullopt;
    sqlite3_bind_int64(stmt, 1, source_id);
    return first_star(stmt);
}

std::optional<GaiaStar> GaiaSqliteCatalog::queryByDesignation(
    const std::string& catalog, const std::string& designation) {
    const auto column = designation_column(catalog);
    if (!db_ || !column) return std::nullopt;
    const std::string sql = "SELECT * FROM stars WHERE " + *column + " = ?";
    sqlite3_stmt* stmt = nullptr;
    if (sqlite3_prepare_v2(db_, sql.c_str(), -1, &stmt, nullptr) != SQLITE_OK)
        return std::nullopt;
    if (!bind_designation(stmt, catalog, designation)) {
        sqlite3_finalize(stmt);
        return std::nullopt;
    }
    return first_star(stmt);
}

size_t GaiaSqliteCatalog::getTotalStars() const {
    if (!db_) return 0;
    sqlite3_stmt* stmt = nullptr;
    if (sqlite3_prepare_v2(db_, "SELECT COUNT(*) FROM stars", -1, &stmt,
                           nullptr) != SQLITE_OK)
        return 0;
    size_t count = 0;
    if (sqlite3_step(stmt) == SQLITE_ROW) count = sqlite3_column_int64(stmt, 0);
    sqlite3_finalize(stmt);
    return count;
}

}  // namespace ioc::gaia
