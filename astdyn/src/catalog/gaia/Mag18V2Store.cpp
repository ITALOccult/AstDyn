#include "Mag18V2Store.hpp"

#include "Mag18V2Constants.hpp"

#include <zlib.h>

#include <cstring>
#include <iostream>

namespace ioc::gaia {

namespace {

bool read_header(FILE* file, Mag18CatalogHeaderV2& header) {
    if (fread(&header, sizeof(Mag18CatalogHeaderV2), 1, file) != 1) {
        std::cerr << "Failed to read catalog header\n";
        return false;
    }
    if (strncmp(header.magic, mag18_v2::MAGIC, mag18_v2::MAGIC_LENGTH) != 0) {
        std::cerr << "Invalid catalog magic. Expected GAIA18V2\n";
        return false;
    }
    if (header.version != mag18_v2::FORMAT_VERSION) {
        std::cerr << "Unsupported catalog version: " << header.version << "\n";
        return false;
    }
    return true;
}

/// Reads @p count entries at @p offset; the messages name the index.
template <typename Entry>
bool read_index(FILE* file, uint64_t offset, std::vector<Entry>& entries,
                const char* name) {
    if (fseek(file, offset, SEEK_SET) != 0) {
        std::cerr << "Failed to seek to " << name << "\n";
        return false;
    }
    if (fread(entries.data(), sizeof(Entry), entries.size(), file) !=
        entries.size()) {
        std::cerr << "Failed to read " << name << "\n";
        return false;
    }
    return true;
}

void print_summary(const Mag18CatalogHeaderV2& header) {
    std::cout << "✅ Opened Mag18 V2 catalog: " << header.total_stars
              << " stars\n";
    std::cout << "   HEALPix: NSIDE=" << header.healpix_nside << ", "
              << header.num_healpix_pixels << " pixels with data\n";
    std::cout << "   Chunks: " << header.total_chunks << " ("
              << header.stars_per_chunk << " stars/chunk)\n";
}

std::optional<std::vector<Mag18RecordV2>> decompressed(
    const std::vector<uint8_t>& compressed, const ChunkInfo& info) {
    std::vector<uint8_t> raw(info.uncompressed_size);
    uLongf raw_size = info.uncompressed_size;
    if (uncompress(raw.data(), &raw_size, compressed.data(),
                   info.compressed_size) != Z_OK)
        return std::nullopt;
    std::vector<Mag18RecordV2> records(info.num_stars);
    memcpy(records.data(), raw.data(),
           info.num_stars * sizeof(Mag18RecordV2));
    return records;
}

}  // namespace

Mag18V2Store::Mag18V2Store(FILE* file, const Mag18CatalogHeaderV2& header)
    : file_(file), header_(header) {}

Mag18V2Store::~Mag18V2Store() { fclose(file_); }

std::unique_ptr<Mag18V2Store> Mag18V2Store::opened(
    const std::string& path, Mag18CatalogHeaderV2& header) {
    FILE* file = fopen(path.c_str(), "rb");
    if (!file) {
        std::cerr << "Failed to open catalog: " << path << std::endl;
        return nullptr;
    }
    if (!read_header(file, header)) {
        fclose(file);
        return nullptr;
    }
    std::unique_ptr<Mag18V2Store> store(new Mag18V2Store(file, header));
    if (!store->load_indices()) return nullptr;
    print_summary(header);
    return store;
}

bool Mag18V2Store::load_indices() {
    if (header_.num_healpix_pixels == 0) {
        std::cerr << "No HEALPix pixels in catalog\n";
        return false;
    }
    pixel_index_.resize(header_.num_healpix_pixels);
    if (!read_index(file_, header_.healpix_index_offset, pixel_index_,
                    "HEALPix index"))
        return false;
    if (header_.total_chunks == 0) {
        std::cerr << "No chunks in catalog\n";
        return false;
    }
    chunk_index_.resize(header_.total_chunks);
    return read_index(file_, header_.chunk_index_offset, chunk_index_,
                      "chunk index");
}

std::optional<std::vector<uint8_t>> Mag18V2Store::compressed_bytes(
    const ChunkInfo& info) {
    std::vector<uint8_t> compressed(info.compressed_size);
    std::lock_guard<std::mutex> lock(file_mutex_);
    if (fseek(file_, info.file_offset, SEEK_SET) != 0) return std::nullopt;
    if (fread(compressed.data(), 1, info.compressed_size, file_) !=
        info.compressed_size)
        return std::nullopt;
    return compressed;
}

std::vector<Mag18RecordV2> Mag18V2Store::chunk(uint64_t chunk_id) {
    if (auto cached = cache_.find(chunk_id)) return *cached;
    if (chunk_id >= header_.total_chunks) return {};
    const ChunkInfo& info = chunk_index_[chunk_id];
    const auto compressed = compressed_bytes(info);
    if (!compressed) return {};
    const auto records = decompressed(*compressed, info);
    if (!records) return {};
    cache_.store(chunk_id, *records);
    return *records;
}

std::optional<Mag18RecordV2> Mag18V2Store::record(uint64_t index) {
    if (index >= header_.total_stars) return std::nullopt;
    const uint64_t chunk_id = index / header_.stars_per_chunk;
    const uint64_t offset_in_chunk = index % header_.stars_per_chunk;
    const auto records = chunk(chunk_id);
    if (records.empty() || offset_in_chunk >= records.size())
        return std::nullopt;
    return records[offset_in_chunk];
}

std::optional<Mag18RecordV2> Mag18V2Store::record_of(uint64_t source_id) {
    uint64_t left = 0;
    uint64_t right = header_.total_stars - 1;
    while (left <= right) {
        const uint64_t mid = left + (right - left) / 2;
        const auto found = record(mid);
        if (!found || found->source_id == source_id) return found;
        if (found->source_id < source_id) {
            left = mid + 1;
        } else {
            if (mid == 0) break;
            right = mid - 1;
        }
    }
    return std::nullopt;
}

}  // namespace ioc::gaia
