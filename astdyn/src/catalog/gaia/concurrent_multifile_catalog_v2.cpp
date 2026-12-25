#include <astdyn/catalog/gaia/concurrent_multifile_catalog_v2.h>

#include "MultiFileChunkCache.hpp"
#include "MultiFileConstants.hpp"
#include "MultiFileIndex.hpp"
#include "MultiFilePixels.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <set>

namespace ioc::gaia {

namespace {

using namespace multifile;

/// Quick declination and RA window around a cone, then the exact test.
struct ConeWindow {
    Cone cone;
    double dec_min;
    double dec_max;
    double ra_min;
    double ra_max;
    bool crosses_zero;
};

ConeWindow window_of(double ra, double dec, double radius) {
    const double cos_dec = std::cos(dec * M_PI / HALF_CIRCLE_DEG);
    const double ra_margin =
        (cos_dec > MIN_COS_DEC) ? radius / cos_dec : HALF_CIRCLE_DEG;
    ConeWindow w{{ra, dec, radius},
                 std::max(-POLE_DEC_DEG, dec - radius),
                 std::min(POLE_DEC_DEG, dec + radius),
                 ra - ra_margin,
                 ra + ra_margin,
                 false};
    w.crosses_zero = (w.ra_min < 0 || w.ra_max > FULL_CIRCLE_DEG);
    if (w.ra_min < 0) w.ra_min += FULL_CIRCLE_DEG;
    if (w.ra_max > FULL_CIRCLE_DEG) w.ra_max -= FULL_CIRCLE_DEG;
    return w;
}

bool is_inside(const ConeWindow& w, const Mag18RecordV2& record) {
    if (record.dec < w.dec_min || record.dec > w.dec_max) return false;
    const bool ra_ok = w.crosses_zero
                           ? (record.ra >= w.ra_min || record.ra <= w.ra_max)
                           : (record.ra >= w.ra_min && record.ra <= w.ra_max);
    if (!ra_ok) return false;
    return angular_distance_deg(w.cone.ra, w.cone.dec, record.ra,
                                record.dec) <= w.cone.radius;
}

GaiaStar star_of(const Mag18RecordV2& record) {
    GaiaStar star;
    star.source_id = record.source_id;
    star.ra = record.ra;
    star.dec = record.dec;
    star.parallax = record.parallax;
    star.pmra = record.pmra;
    star.pmdec = record.pmdec;
    star.phot_g_mean_mag = record.g_mag;
    star.bp_rp = record.bp_rp;
    star.phot_bp_mean_mag = record.bp_mag;
    star.phot_rp_mean_mag = record.rp_mag;
    return star;
}

/// Counts a reader for as long as it lives.
class ReaderGuard {
public:
    explicit ReaderGuard(std::atomic<size_t>& readers) : readers_(readers) {
        readers_++;
    }
    ~ReaderGuard() { readers_--; }

private:
    std::atomic<size_t>& readers_;
};

/// Calls @p take with each record of a chunk until it says stop; false
/// once stopped.
bool visit_chunk(MultiFileChunkCache& cache, uint64_t chunk_id,
                 const std::function<bool(const Mag18RecordV2&)>& take) {
    const auto chunk = cache.chunk(chunk_id);
    if (!chunk) return true;
    std::shared_lock<std::shared_mutex> lock(chunk->access_mutex);
    for (const auto& record : chunk->records)
        if (!take(record)) return false;
    return true;
}

/// Up to @p max_results stars of @p window in @p chunks; 0 means all.
std::vector<GaiaStar> stars_in_window(MultiFileChunkCache& cache,
                                      const std::set<uint32_t>& chunks,
                                      const ConeWindow& window,
                                      size_t max_results) {
    std::vector<GaiaStar> results;
    const auto take = [&](const Mag18RecordV2& record) {
        if (!is_inside(window, record)) return true;
        results.push_back(star_of(record));
        return max_results == 0 || results.size() < max_results;
    };
    for (uint32_t chunk_id : chunks)
        if (!visit_chunk(cache, chunk_id, take)) break;
    return results;
}

}  // namespace

ConcurrentCatalogFiles::ConcurrentCatalogFiles(const std::string& catalog_dir,
                                               size_t max_cached_chunks) {
    auto index = MultiFileIndex::loaded(catalog_dir);
    if (!index)
        throw std::runtime_error("Failed to load catalog metadata from: " +
                                 catalog_dir);
    index_ = std::make_unique<MultiFileIndex>(std::move(*index));
    cache_ = std::make_unique<MultiFileChunkCache>(ChunkStore{
        catalog_dir, index_->header().total_chunks, max_cached_chunks});
}

ConcurrentCatalogFiles::~ConcurrentCatalogFiles() = default;

std::vector<GaiaStar> ConcurrentMultiFileCatalogV2::queryCone(
    double ra, double dec, double radius, size_t max_results) {
    const ReaderGuard reader(active_readers_);
    std::set<uint32_t> chunks = index_->chunks_for_cone(ra, dec, radius);
    std::erase_if(chunks, [&](uint32_t id) { return id >= getNumChunks(); });
    return stars_in_window(*cache_, chunks, window_of(ra, dec, radius),
                           max_results);
}

std::optional<GaiaStar> ConcurrentMultiFileCatalogV2::queryBySourceId(
    uint64_t source_id) {
    const ReaderGuard reader(active_readers_);
    std::optional<GaiaStar> found;
    const auto take = [&](const Mag18RecordV2& record) {
        if (record.source_id == source_id) found = star_of(record);
        return !found;
    };
    for (uint64_t chunk_id = 0; chunk_id < getNumChunks(); ++chunk_id)
        if (!visit_chunk(*cache_, chunk_id, take)) break;
    return found;
}

uint64_t ConcurrentCatalogFiles::getTotalStars() const {
    return index_->header().total_stars;
}

uint64_t ConcurrentCatalogFiles::getNumChunks() const {
    return index_->header().total_chunks;
}

uint32_t ConcurrentCatalogFiles::getNumPixels() const {
    return index_->header().num_healpix_pixels;
}

double ConcurrentCatalogFiles::getMagLimit() const {
    return index_->header().mag_limit;
}

ConcurrentMultiFileCatalogV2::ConcurrencyStats
ConcurrentMultiFileCatalogV2::getStats() const {
    const auto c = cache_->counters();
    const size_t total_queries = c.hits + c.misses;
    const double hit_rate =
        total_queries > 0 ? (c.hits * PERCENT) / total_queries : 0.0;
    return {c.hits,  c.misses, c.chunks, c.bytes / BYTES_PER_MB,
            active_readers_.load(), hit_rate};
}

void ConcurrentMultiFileCatalogV2::clearCache() { cache_->clear(); }

void ConcurrentMultiFileCatalogV2::preloadChunks(
    const std::vector<uint64_t>& chunk_ids) {
    for (uint64_t chunk_id : chunk_ids) cache_->chunk(chunk_id);
}

}  // namespace ioc::gaia
