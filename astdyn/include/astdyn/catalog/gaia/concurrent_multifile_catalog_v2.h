#pragma once

#ifndef IOC_GAIALIB_CONCURRENT_MULTIFILE_CATALOG_V2_H
#define IOC_GAIALIB_CONCURRENT_MULTIFILE_CATALOG_V2_H

#include "gaia_catalog_defaults.h"
#include <atomic>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include "gaia_mag18_format_v2.h"
#include "types.h"

namespace ioc {
namespace gaia {

class MultiFileIndex;
class MultiFileChunkCache;

/** @brief The catalogue on disk: index, chunk cache and global figures. */
class ConcurrentCatalogFiles {
public:
    /**
     * @brief Load catalog from multi-file directory
     * @param catalog_dir Directory containing metadata.dat and chunks/
     * @param max_cached_chunks Maximum chunks to keep in memory (default: 50)
     */
    explicit ConcurrentCatalogFiles(
        const std::string& catalog_dir,
        size_t max_cached_chunks = MULTIFILE_CACHED_CHUNKS);

    /**
     * @brief Destructor
     */
    ~ConcurrentCatalogFiles();

    /// Stars in the catalogue.
    uint64_t getTotalStars() const;
    /// Chunk files.
    uint64_t getNumChunks() const;
    /// Pixels in the index.
    uint32_t getNumPixels() const;
    /// Faintest G magnitude.
    double getMagLimit() const;

protected:
    std::unique_ptr<MultiFileIndex> index_;
    std::unique_ptr<MultiFileChunkCache> cache_;
    mutable std::atomic<size_t> active_readers_{0};
};

/**
 * @brief Thread-safe multi-file catalog optimized for concurrent access
 *
 * The directory holds metadata.dat (header, pixel index, chunk lists) and
 * chunks/chunk_NNN.dat (raw Mag18RecordV2 records). Non-copyable and
 * non-movable.
 */
class ConcurrentMultiFileCatalogV2 : public ConcurrentCatalogFiles {
public:
    using ConcurrentCatalogFiles::ConcurrentCatalogFiles;

    /**
     * @brief Thread-safe cone search
     */
    std::vector<GaiaStar> queryCone(double ra, double dec, double radius,
                                    size_t max_results = 0);

    /**
     * @brief Thread-safe search by source_id (scans every chunk)
     */
    std::optional<GaiaStar> queryBySourceId(uint64_t source_id);

    /**
     * @brief Get concurrency statistics
     */
    struct ConcurrencyStats {
        size_t cache_hits;
        size_t cache_misses;
        size_t chunks_loaded;
        size_t memory_used_mb;
        size_t active_readers;
        double hit_rate;
    };

    /// Cache and reader counters.
    ConcurrencyStats getStats() const;

    /**
     * @brief Preload specific chunks into cache
     */
    void preloadChunks(const std::vector<uint64_t>& chunk_ids);

    /**
     * @brief Clear cache (thread-safe)
     */
    void clearCache();
};

}  // namespace gaia
}  // namespace ioc

#endif  // IOC_GAIALIB_CONCURRENT_MULTIFILE_CATALOG_V2_H
