#include <astdyn/catalog/gaia/gaia_mag18_catalog_v2.h>

#include "Mag18V2Constants.hpp"
#include "Mag18V2Scan.hpp"

#include <algorithm>
#include <stdexcept>

namespace ioc::gaia {

namespace {

bool is_brighter(const GaiaStar& a, const GaiaStar& b) {
    return a.phot_g_mean_mag < b.phot_g_mean_mag;
}

}  // namespace

Mag18CatalogV2::Mag18CatalogV2() = default;

Mag18CatalogV2::Mag18CatalogV2(const std::string& catalog_path)
    : Mag18CatalogV2() {
    if (!open(catalog_path))
        throw std::runtime_error("Failed to open catalog: " + catalog_path);
}

Mag18CatalogV2::~Mag18CatalogV2() = default;

bool Mag18CatalogV2::open(const std::string& catalog_path) {
    store_ = Mag18V2Store::opened(catalog_path, header_);
    return store_ != nullptr;
}

void Mag18CatalogV2::close() { store_.reset(); }

std::optional<Mag18RecordV2> Mag18CatalogV2::getExtendedRecord(
    uint64_t source_id) {
    if (!store_) return std::nullopt;
    return store_->record_of(source_id);
}

std::optional<GaiaStar> Mag18CatalogV2::queryBySourceId(uint64_t source_id) {
    const auto record = getExtendedRecord(source_id);
    if (!record) return std::nullopt;
    return mag18_v2::star_of(*record);
}

std::vector<GaiaStar> Mag18CatalogV2::queryConeWithMagnitude(
    const MagnitudeCone& cone, size_t max_results) {
    if (!store_) return {};
    const auto pixels = getPixelsInCone(cone.ra, cone.dec, cone.radius);
    if (!isParallelEnabled() || pixels.size() < mag18_v2::MIN_PARALLEL_PIXELS)
        return mag18_v2::scanned_stars(*store_, pixels, cone, max_results);
    return mag18_v2::scanned_stars_in_parallel(*store_, pixels, cone,
                                               max_results);
}

std::vector<GaiaStar> Mag18CatalogV2::queryCone(double ra, double dec,
                                                double radius,
                                                size_t max_results) {
    return queryConeWithMagnitude(mag18_v2::plain_cone(ra, dec, radius),
                                  max_results);
}

std::vector<GaiaStar> Mag18CatalogV2::queryBrightest(double ra, double dec,
                                                     double radius,
                                                     size_t num_stars) {
    auto stars = queryCone(ra, dec, radius, 0);
    if (stars.size() <= num_stars) {
        std::sort(stars.begin(), stars.end(), is_brighter);
        return stars;
    }
    std::partial_sort(stars.begin(), stars.begin() + num_stars, stars.end(),
                      is_brighter);
    stars.resize(num_stars);
    return stars;
}

size_t Mag18CatalogV2::countInCone(double ra, double dec, double radius) {
    if (!store_) return 0;
    return mag18_v2::counted_stars(*store_, getPixelsInCone(ra, dec, radius),
                                   mag18_v2::plain_cone(ra, dec, radius));
}

}  // namespace ioc::gaia
