#pragma once
/// File, indices and records of an open Mag18 V2 catalogue.

#include "astdyn/core/NonCopyable.hpp"
#include "Mag18V2ChunkCache.hpp"

#include <cstdio>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

namespace ioc::gaia {

/** @brief The catalogue file and the indices of its chunks. */
class Mag18V2File : private astdyn::core::NonCopyable {
public:
    ~Mag18V2File();

    /// Pixels holding stars, sorted by pixel number.
    const std::vector<HEALPixIndexEntry>& pixel_index() const {
        return pixel_index_;
    }

protected:
    Mag18V2File(FILE* file, const Mag18CatalogHeaderV2& header);
    bool load_indices();
    std::optional<std::vector<uint8_t>> compressed_bytes(
        const ChunkInfo& info);

    FILE* file_;
    std::mutex file_mutex_;
    Mag18CatalogHeaderV2 header_;
    std::vector<HEALPixIndexEntry> pixel_index_;
    std::vector<ChunkInfo> chunk_index_;
};

class Mag18V2Store : public Mag18V2File {
public:
    using Mag18V2File::Mag18V2File;

    /// Opens a catalogue and fills @p header; reports on std::cerr and
    /// returns null when the file or its indices cannot be read.
    static std::unique_ptr<Mag18V2Store> opened(const std::string& path,
                                                Mag18CatalogHeaderV2& header);

    /// Record at a global index, in source_id order.
    std::optional<Mag18RecordV2> record(uint64_t index);

    /// Record with this source_id (binary search).
    std::optional<Mag18RecordV2> record_of(uint64_t source_id);

private:
    std::vector<Mag18RecordV2> chunk(uint64_t chunk_id);
    Mag18V2ChunkCache cache_;
};

}  // namespace ioc::gaia
