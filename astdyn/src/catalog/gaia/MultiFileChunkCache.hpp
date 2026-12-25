#pragma once
/// Chunk files of a multi-file V2 catalogue, kept in memory up to a limit.

#include <astdyn/catalog/gaia/gaia_mag18_format_v2.h>

#include <atomic>
#include <chrono>
#include <cstdint>
#include <memory>
#include <shared_mutex>
#include <string>
#include <unordered_map>
#include <vector>

namespace ioc::gaia {

/// Records of one chunk file; readers share its lock.
struct MultiFileChunk {
    uint64_t chunk_id;
    std::vector<Mag18RecordV2> records;
    std::chrono::steady_clock::time_point last_access;
    mutable std::shared_mutex access_mutex;

    MultiFileChunk(uint64_t id, std::vector<Mag18RecordV2> data)
        : chunk_id(id),
          records(std::move(data)),
          last_access(std::chrono::steady_clock::now()) {}
};

/// Where the chunks are and how many of them can stay in memory.
struct ChunkStore {
    std::string catalog_dir;
    uint64_t total_chunks;
    size_t max_cached_chunks;
};

class MultiFileChunkCache {
public:
    explicit MultiFileChunkCache(const ChunkStore& store);

    /// The chunk, from memory or from its file; null when unreadable.
    std::shared_ptr<MultiFileChunk> chunk(uint64_t chunk_id);

    /// Counters for getStats(): hits, misses, chunks and bytes in memory.
    struct Counters {
        size_t hits;
        size_t misses;
        size_t chunks;
        size_t bytes;
    };
    Counters counters() const;

    void clear();

private:
    /// The chunk in memory, marked as just used; null when it is not there.
    std::shared_ptr<MultiFileChunk> cached(uint64_t chunk_id) const;
    void keep(const std::shared_ptr<MultiFileChunk>& loaded);
    std::shared_ptr<MultiFileChunk> read_file(uint64_t chunk_id) const;

    using Chunks =
        std::unordered_map<uint64_t, std::shared_ptr<MultiFileChunk>>;

    ChunkStore store_;
    mutable std::shared_mutex mutex_;
    Chunks chunks_;
    mutable std::atomic<size_t> hits_{0};
    mutable std::atomic<size_t> misses_{0};
};

}  // namespace ioc::gaia
