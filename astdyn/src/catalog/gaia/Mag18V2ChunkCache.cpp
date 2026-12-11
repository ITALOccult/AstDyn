#include "Mag18V2ChunkCache.hpp"

#include <algorithm>
#include <mutex>

namespace ioc::gaia {

Mag18V2ChunkCache::Mag18V2ChunkCache() {
    entries_.reserve(MAG18_V2_CACHED_CHUNKS);
}

std::optional<std::vector<Mag18RecordV2>> Mag18V2ChunkCache::find(
    uint64_t chunk_id) {
    std::shared_lock<std::shared_mutex> lock(mutex_);
    for (auto& cached : entries_) {
        if (cached.chunk_id != chunk_id) continue;
        cached.access_count.fetch_add(1, std::memory_order_relaxed);
        return cached.records;
    }
    return std::nullopt;
}

void Mag18V2ChunkCache::store(uint64_t chunk_id,
                              const std::vector<Mag18RecordV2>& records) {
    std::unique_lock<std::shared_mutex> lock(mutex_);
    if (entries_.size() < MAG18_V2_CACHED_CHUNKS) {
        entries_.emplace_back(chunk_id, records, 1);
        return;
    }
    auto lru = std::min_element(
        entries_.begin(), entries_.end(), [](const Entry& a, const Entry& b) {
            return a.access_count.load() < b.access_count.load();
        });
    lru->chunk_id = chunk_id;
    lru->records = records;
    lru->access_count.store(1);
}

}  // namespace ioc::gaia
