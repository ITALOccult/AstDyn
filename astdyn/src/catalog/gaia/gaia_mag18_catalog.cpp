#include <astdyn/catalog/gaia/gaia_mag18_catalog.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <limits>

#include "GaiaMag18Constants.hpp"

namespace fs = std::filesystem;

namespace ioc_gaialib {

namespace {

namespace format = mag18_format;

bool has_mag18_signature(const Mag18CatalogHeader& header) {
    return std::strncmp(header.magic, format::MAGIC, format::MAGIC_LENGTH) ==
               0 &&
           header.version == format::FORMAT_VERSION;
}

/// The record's position and photometry; the compressed catalog has no
/// proper motion and no errors.
ioc::gaia::GaiaStar record_to_star(const Mag18Record& record) {
    ioc::gaia::GaiaStar star;
    star.source_id = record.source_id;
    star.ra = record.ra;
    star.dec = record.dec;
    star.phot_g_mean_mag = record.g_mag;
    star.phot_bp_mean_mag = record.bp_mag;
    star.phot_rp_mean_mag = record.rp_mag;
    star.parallax = record.parallax;
    star.pmra = 0.0;
    star.pmdec = 0.0;
    star.parallax_error = 0.0;
    star.pmra_error = 0.0;
    star.pmdec_error = 0.0;
    return star;
}

/// Haversine distance between two positions, all in degrees.
double angular_distance_deg(double ra1, double dec1, double ra2, double dec2) {
    const double deg2rad = M_PI / format::HALF_TURN_DEG;
    ra1 *= deg2rad;
    dec1 *= deg2rad;
    ra2 *= deg2rad;
    dec2 *= deg2rad;
    double dra = ra2 - ra1;
    double ddec = dec2 - dec1;
    double a =
        std::sin(ddec / 2) * std::sin(ddec / 2) +
        std::cos(dec1) * std::cos(dec2) * std::sin(dra / 2) * std::sin(dra / 2);
    double c = 2 * std::atan2(std::sqrt(a), std::sqrt(1 - a));
    return c / deg2rad;
}

bool is_match(const Mag18Record& record, const Mag18ConeQuery& query) {
    if (record.g_mag < query.mag_min || record.g_mag > query.mag_max)
        return false;
    return angular_distance_deg(query.ra, query.dec, record.ra, record.dec) <=
           query.radius;
}

Mag18ConeQuery any_magnitude(double ra, double dec, double radius) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    return {ra, dec, radius, -infinity, infinity};
}

}  // namespace

GaiaMag18Catalog::GaiaMag18Catalog(const std::string& catalog_file)
    : catalog_file_(catalog_file), loaded_(false), gz_file_(nullptr) {
    loaded_ = loadHeader();
}

GaiaMag18Catalog::~GaiaMag18Catalog() {
    if (gz_file_) {
        gzclose(gz_file_);
        gz_file_ = nullptr;
    }
}

bool GaiaMag18Catalog::loadHeader() {
    gz_file_ = gzopen(catalog_file_.c_str(), "rb");
    if (!gz_file_) return false;
    const int bytes_read = gzread(gz_file_, &header_, sizeof(header_));
    const bool is_valid =
        bytes_read == sizeof(header_) && has_mag18_signature(header_);
    if (!is_valid) {
        gzclose(gz_file_);
        gz_file_ = nullptr;
    }
    return is_valid;
}

GaiaMag18Catalog::Statistics GaiaMag18Catalog::getStatistics() const {
    Statistics stats;
    stats.total_stars = header_.total_stars;
    stats.mag_limit = header_.mag_limit;
    stats.uncompressed_size = header_.data_size;
    stats.file_size = 0;
    stats.compression_ratio = 0.0;
    if (fs::exists(catalog_file_)) {
        stats.file_size = fs::file_size(catalog_file_);
        if (stats.uncompressed_size > 0)
            stats.compression_ratio =
                format::PERCENT *
                (1.0 - (double)stats.file_size / stats.uncompressed_size);
    }
    return stats;
}

std::optional<Mag18Record> GaiaMag18Catalog::readRecord(uint64_t index) const {
    if (!loaded_ || !gz_file_ || index >= header_.total_stars)
        return std::nullopt;
    z_off_t pos = header_.data_offset + (index * sizeof(Mag18Record));
    if (gzseek(gz_file_, pos, SEEK_SET) < 0) return std::nullopt;
    Mag18Record record;
    if (gzread(gz_file_, &record, sizeof(record)) != sizeof(record))
        return std::nullopt;
    return record;
}

std::optional<ioc::gaia::GaiaStar> GaiaMag18Catalog::queryBySourceId(
    uint64_t source_id) const {
    if (!loaded_) return std::nullopt;
    // Binary search: the catalog is sorted by source_id.
    uint64_t left = 0;
    uint64_t right = header_.total_stars - 1;
    while (left <= right) {
        const uint64_t mid = left + (right - left) / 2;
        const auto record = readRecord(mid);
        if (!record) return std::nullopt;
        if (record->source_id == source_id) return record_to_star(*record);
        if (record->source_id < source_id)
            left = mid + 1;
        else if (mid == 0)
            break;
        else
            right = mid - 1;
    }
    return std::nullopt;
}

std::vector<ioc::gaia::GaiaStar> GaiaMag18Catalog::matchingStars(
    const Mag18ConeQuery& query, size_t max_results) const {
    std::vector<ioc::gaia::GaiaStar> results;
    results.reserve(max_results > 0 ? max_results
                                    : format::DEFAULT_RESULT_CAPACITY);
    for (uint64_t i = 0; i < header_.total_stars; ++i) {
        const auto record = readRecord(i);
        if (!record || !is_match(*record, query)) continue;
        results.push_back(record_to_star(*record));
        if (max_results > 0 && results.size() >= max_results) break;
    }
    return results;
}

std::vector<ioc::gaia::GaiaStar> GaiaMag18Catalog::queryCone(
    double ra, double dec, double radius, size_t max_results) const {
    if (!loaded_) return {};
    std::cout << "[GaiaMag18Catalog] DEBUG: queryCone RA=" << ra
              << " Dec=" << dec << " Radius=" << radius
              << " TotalStars=" << header_.total_stars << "\n";
    return matchingStars(any_magnitude(ra, dec, radius), max_results);
}

std::vector<ioc::gaia::GaiaStar> GaiaMag18Catalog::queryConeWithMagnitude(
    const Mag18ConeQuery& query, size_t max_results) const {
    if (!loaded_) return {};
    return matchingStars(query, max_results);
}

std::vector<ioc::gaia::GaiaStar> GaiaMag18Catalog::queryBrightest(
    double ra, double dec, double radius, size_t n_brightest) const {
    auto all_stars = queryCone(ra, dec, radius, 0);
    std::partial_sort(
        all_stars.begin(),
        all_stars.begin() + std::min(n_brightest, all_stars.size()),
        all_stars.end(),
        [](const ioc::gaia::GaiaStar& a, const ioc::gaia::GaiaStar& b) {
            return a.phot_g_mean_mag < b.phot_g_mean_mag;
        });
    if (all_stars.size() > n_brightest) all_stars.resize(n_brightest);
    return all_stars;
}

size_t GaiaMag18Catalog::countInCone(double ra, double dec,
                                     double radius) const {
    if (!loaded_) return 0;
    return matchingStars(any_magnitude(ra, dec, radius), 0).size();
}

}  // namespace ioc_gaialib
