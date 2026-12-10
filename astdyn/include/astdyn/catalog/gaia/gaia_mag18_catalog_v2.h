#ifndef GAIA_MAG18_CATALOG_V2_H
#define GAIA_MAG18_CATALOG_V2_H

#include "types.h"
#include <string>
#include <vector>
#include <memory>
#include <zlib.h>
#include <cstdint>
#include <mutex>
#include <shared_mutex>
#include <atomic>
#include "gaia_mag18_format_v2.h"

namespace ioc {
namespace gaia {

/**
 * @brief Gaia Mag18 Catalog V2 Reader with spatial indexing
 * @deprecated Use UnifiedGaiaCatalog with "compressed_v2" configuration
 * instead.
 */
class [[deprecated("Use UnifiedGaiaCatalog instead")]] Mag18CatalogV2 {
public:
    Mag18CatalogV2();
    explicit Mag18CatalogV2(const std::string& catalog_path);
    ~Mag18CatalogV2();

    /**
     * @brief Open and load catalog with indices
     */
    bool open(const std::string& catalog_path);

    /**
     * @brief Close catalog and free resources
     */
    void close();

    /**
     * @brief Get catalog statistics
     */
    uint64_t getTotalStars() const { return header_.total_stars; }
    double getMagLimit() const { return header_.mag_limit; }
    uint32_t getNumPixels() const { return header_.num_healpix_pixels; }
    uint64_t getNumChunks() const { return header_.total_chunks; }

    /**
     * @brief Query by Gaia source_id (binary search, <1 ms)
     */
    std::optional<GaiaStar> queryBySourceId(uint64_t source_id);

    /**
     * @brief Cone search using HEALPix index (target: 50 ms for 0.5°)
     * @param ra Right Ascension (degrees)
     * @param dec Declination (degrees)
     * @param radius Search radius (degrees)
     * @param max_results Maximum number of results (0 = no limit)
     * @return Vector of stars within cone
     */
    std::vector<GaiaStar> queryCone(double ra, double dec, double radius,
                                    size_t max_results = 0);

    /**
     * @brief Cone search with magnitude filter (optimized)
     */
    std::vector<GaiaStar> queryConeWithMagnitude(double ra, double dec,
                                                 double radius, double mag_min,
                                                 double mag_max,
                                                 size_t max_results = 0);

    /**
     * @brief Get N brightest stars in cone (optimized)
     */
    std::vector<GaiaStar> queryBrightest(double ra, double dec, double radius,
                                         size_t num_stars);

    /**
     * @brief Count stars in cone (fast, no star loading)
     */
    size_t countInCone(double ra, double dec, double radius);

    /**
     * @brief Get HEALPix pixel for position
     */
    uint32_t getHEALPixPixel(double ra, double dec) const;

    /**
     * @brief Get all pixels that intersect with cone
     */
    std::vector<uint32_t> getPixelsInCone(double ra, double dec,
                                          double radius) const;

    /**
     * Get extended star information (V2 format)
     */
    std::optional<Mag18RecordV2> getExtendedRecord(uint64_t source_id);

    /**
     * @brief Enable/disable parallel processing
     * @param enable True to enable parallel queries
     * @param num_threads Number of threads (0 = auto-detect)
     */
    void setParallelProcessing(bool enable, size_t num_threads = 0);

    /**
     * @brief Check if parallel processing is enabled
     */
    bool isParallelEnabled() const { return enable_parallel_.load(); }

    /**
     * @brief Get number of threads used for parallel processing
     */
    size_t getNumThreads() const { return num_threads_; }

private:
    std::string catalog_path_;
    FILE* file_;
    mutable std::mutex file_mutex_;  // Protects file operations
    Mag18CatalogHeaderV2 header_;

    // HEALPix spatial index (loaded in memory for fast queries) - READ ONLY
    // after load
    std::vector<HEALPixIndexEntry> healpix_index_;

    // Chunk index (loaded in memory) - READ ONLY after load
    std::vector<ChunkInfo> chunk_index_;

    // Parallelization settings
    std::atomic<bool> enable_parallel_;
    size_t num_threads_;

    // Chunk cache (LRU, keep last N decompressed chunks) - THREAD SAFE
    struct ChunkCache {
        uint64_t chunk_id;
        std::vector<Mag18RecordV2> records;
        std::atomic<size_t> access_count;

        ChunkCache() : chunk_id(0), access_count(0) {}
        ChunkCache(uint64_t id, std::vector<Mag18RecordV2> recs, size_t count)
            : chunk_id(id), records(std::move(recs)), access_count(count) {}

        // Move constructor (atomic requires explicit move)
        ChunkCache(ChunkCache&& other) noexcept
            : chunk_id(other.chunk_id),
              records(std::move(other.records)),
              access_count(other.access_count.load()) {}

        // Move assignment (atomic requires explicit move)
        ChunkCache& operator=(ChunkCache&& other) noexcept {
            if (this != &other) {
                chunk_id = other.chunk_id;
                records = std::move(other.records);
                access_count.store(other.access_count.load());
            }
            return *this;
        }

        // Delete copy operations (atomics can't be copied)
        ChunkCache(const ChunkCache&) = delete;
        ChunkCache& operator=(const ChunkCache&) = delete;
    };
    static constexpr size_t MAX_CACHED_CHUNKS = MAG18_V2_CACHED_CHUNKS;
    mutable std::vector<ChunkCache> chunk_cache_;
    mutable std::shared_mutex cache_mutex_;  // Reader-writer lock for cache

    // Internal methods
    bool loadHeader();
    bool loadHEALPixIndex();
    bool loadChunkIndex();

    std::optional<Mag18RecordV2> readRecord(uint64_t index);
    std::vector<Mag18RecordV2> readChunk(uint64_t chunk_id);

    GaiaStar recordToStar(const Mag18RecordV2& record) const;

    double angularDistance(double ra1, double dec1, double ra2,
                           double dec2) const;

    // HEALPix helpers
    uint32_t ang2pix_nest(double theta, double phi) const;
    void pix2ang_nest(uint32_t pixel, double& theta, double& phi) const;
    void query_disc(double theta, double phi, double radius,
                    std::vector<uint32_t>& pixels) const;
};

}  // namespace gaia
}  // namespace ioc

#endif  // GAIA_MAG18_CATALOG_V2_H
