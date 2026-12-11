#pragma once
/// File, indices and records of an open Mag18 V2 catalogue.

#include "Mag18V2ChunkCache.hpp"

#include <cstdio>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

namespace ioc::gaia {

class Mag18V2Store {
public:
    /// Opens a catalogue and fills @p header; reports on std::cerr and
    /// returns null when the file or its indices cannot be read.
    static std::unique_ptr<Mag18V2Store> opened(const std::string& path,
                                                Mag18CatalogHeaderV2& header);
    ~Mag18V2Store();
    Mag18V2Store(const Mag18V2Store&) = delete;
    Mag18V2Store& operator=(const Mag18V2Store&) = delete;

    /// Record at a global index, in source_id order.
    std::optional<Mag18RecordV2> record(uint64_t index);

    /// Record with this source_id (binary search).
    std::optional<Mag18RecordV2> record_of(uint64_t source_id);

    /// Pixels holding stars, sorted by pixel number.
    const std::vector<HEALPixIndexEntry>& pixel_index() const {
        return pixel_index_;
    }

private:
    Mag18V2Store(FILE* file, const Mag18CatalogHeaderV2& header);
    bool load_indices();
    std::vector<Mag18RecordV2> chunk(uint64_t chunk_id);
    std::optional<std::vector<uint8_t>> compressed_bytes(
        const ChunkInfo& info);

    FILE* file_;
    std::mutex file_mutex_;
    Mag18CatalogHeaderV2 header_;
    std::vector<HEALPixIndexEntry> pixel_index_;
    std::vector<ChunkInfo> chunk_index_;
    Mag18V2ChunkCache cache_;
};

}  // namespace ioc::gaia
