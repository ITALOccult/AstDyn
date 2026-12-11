#include "MultiFileChunkCache.hpp"

#include "MultiFileConstants.hpp"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <mutex>

namespace ioc::gaia {

namespace {

// At least CHUNK_DIGITS digits, more from chunk 1000 on (as %03d).
std::string chunk_path(const std::string& catalog_dir, uint64_t chunk_id) {
    const std::string number = std::to_string(chunk_id);
    const std::size_t padding =
        multifile::CHUNK_DIGITS - std::min(number.length(),
                                           multifile::CHUNK_DIGITS);
    return catalog_dir + multifile::CHUNK_PREFIX +
           std::string(padding, '0') + number + multifile::CHUNK_SUFFIX;
}

}  // namespace

MultiFileChunkCache::MultiFileChunkCache(const ChunkStore& store)
    : store_(store) {
    chunks_.reserve(store.max_cached_chunks * 2);
}

std::shared_ptr<MultiFileChunk> MultiFileChunkCache::cached(
    uint64_t chunk_id) {
    const auto it = chunks_.find(chunk_id);
    if (it == chunks_.end()) return nullptr;
    it->second->last_access = std::chrono::steady_clock::now();
    hits_++;
    return it->second;
}

std::shared_ptr<MultiFileChunk> MultiFileChunkCache::chunk(uint64_t chunk_id) {
    {
        std::shared_lock<std::shared_mutex> lock(mutex_);
        if (auto found = cached(chunk_id)) return found;
    }
    std::unique_lock<std::shared_mutex> lock(mutex_);
    if (auto found = cached(chunk_id)) return found;
    misses_++;
    auto loaded = read_file(chunk_id);
    if (!loaded) return nullptr;
    if (chunks_.size() >= store_.max_cached_chunks) evict_oldest();
    chunks_[chunk_id] = loaded;
    return loaded;
}

std::shared_ptr<MultiFileChunk> MultiFileChunkCache::read_file(
    uint64_t chunk_id) const {
    if (chunk_id >= store_.total_chunks) return nullptr;
    const std::string path = chunk_path(store_.catalog_dir, chunk_id);
    std::ifstream file(path, std::ios::binary);
    if (!file) {
        std::cerr << "Cannot open chunk file: " << path << std::endl;
        return nullptr;
    }
    file.seekg(0, std::ios::end);
    const size_t file_size = file.tellg();
    file.seekg(0, std::ios::beg);
    std::vector<Mag18RecordV2> records(file_size / sizeof(Mag18RecordV2));
    file.read(reinterpret_cast<char*>(records.data()), file_size);
    if (!file) {
        std::cerr << "Failed to read chunk data: " << path << std::endl;
        return nullptr;
    }
    return std::make_shared<MultiFileChunk>(chunk_id, std::move(records));
}

void MultiFileChunkCache::evict_oldest() {
    const size_t to_remove =
        std::max<size_t>(store_.max_cached_chunks / multifile::EVICTED_FRACTION,
                         1);
    std::vector<std::pair<std::chrono::steady_clock::time_point, uint64_t>>
        access_times;
    access_times.reserve(chunks_.size());
    for (const auto& [chunk_id, data] : chunks_)
        access_times.emplace_back(data->last_access, chunk_id);
    std::sort(access_times.begin(), access_times.end());
    for (size_t i = 0; i < std::min(to_remove, access_times.size()); i++)
        chunks_.erase(access_times[i].second);
}

MultiFileChunkCache::Counters MultiFileChunkCache::counters() const {
    std::shared_lock<std::shared_mutex> lock(mutex_);
    size_t bytes = 0;
    for (const auto& [chunk_id, data] : chunks_)
        bytes += data->records.size() * sizeof(Mag18RecordV2);
    return {hits_.load(), misses_.load(), chunks_.size(), bytes};
}

void MultiFileChunkCache::clear() {
    std::unique_lock<std::shared_mutex> lock(mutex_);
    chunks_.clear();
}

}  // namespace ioc::gaia
