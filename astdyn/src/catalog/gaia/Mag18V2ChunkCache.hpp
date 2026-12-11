#pragma once
/// Last decompressed chunks of a Mag18 V2 catalogue, shared by threads.

#include <astdyn/catalog/gaia/gaia_mag18_format_v2.h>

#include <atomic>
#include <cstdint>
#include <optional>
#include <shared_mutex>
#include <vector>

namespace ioc::gaia {

class Mag18V2ChunkCache {
public:
    Mag18V2ChunkCache();

    /// Records of a cached chunk (counted as one more access).
    std::optional<std::vector<Mag18RecordV2>> find(uint64_t chunk_id);

    /// Caches a chunk, replacing the least accessed one when full.
    void store(uint64_t chunk_id, const std::vector<Mag18RecordV2>& records);

private:
    struct Entry {
        uint64_t chunk_id;
        std::vector<Mag18RecordV2> records;
        std::atomic<size_t> access_count;

        Entry(uint64_t id, std::vector<Mag18RecordV2> recs, size_t count)
            : chunk_id(id), records(std::move(recs)), access_count(count) {}
        Entry(Entry&& other) noexcept
            : chunk_id(other.chunk_id),
              records(std::move(other.records)),
              access_count(other.access_count.load()) {}
    };

    std::vector<Entry> entries_;
    std::shared_mutex mutex_;
};

}  // namespace ioc::gaia
