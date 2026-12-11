#include "MultiFileIndex.hpp"

#include "MultiFileConstants.hpp"
#include "MultiFilePixels.hpp"

#include <algorithm>
#include <fstream>
#include <iostream>

namespace ioc::gaia {

namespace {

template <typename Entry>
bool read_entries(std::istream& file, std::vector<Entry>& entries,
                  const char* what) {
    file.read(reinterpret_cast<char*>(entries.data()),
              entries.size() * sizeof(Entry));
    if (file) return true;
    std::cerr << "Failed to read " << what << std::endl;
    return false;
}

size_t chunk_list_length(const std::vector<PixelChunkEntry>& pixels) {
    size_t total = 0;
    for (const auto& entry : pixels) total += entry.num_chunks;
    return total;
}

}  // namespace

std::optional<MultiFileIndex> MultiFileIndex::loaded(
    const std::string& catalog_dir) {
    const std::string path = catalog_dir + multifile::METADATA_FILE;
    std::ifstream file(path, std::ios::binary);
    if (!file) {
        std::cerr << "Cannot open metadata file: " << path << std::endl;
        return std::nullopt;
    }
    MultiFileIndex index;
    if (!index.read(file)) return std::nullopt;
    return index;
}

bool MultiFileIndex::read(std::istream& file) {
    file.read(reinterpret_cast<char*>(&header_), sizeof(header_));
    if (!file) {
        std::cerr << "Failed to read catalog header" << std::endl;
        return false;
    }
    pixel_index_.resize(header_.num_healpix_pixels);
    if (!read_entries(file, pixel_index_, "pixel index")) return false;
    chunk_lists_.resize(chunk_list_length(pixel_index_));
    return read_entries(file, chunk_lists_, "chunk lists");
}

void MultiFileIndex::add_chunks_of(uint32_t pixel,
                                   std::set<uint32_t>& chunks) const {
    const auto it = std::lower_bound(
        pixel_index_.begin(), pixel_index_.end(), pixel,
        [](const PixelChunkEntry& entry, uint32_t pix) {
            return entry.pixel_id < pix;
        });
    if (it == pixel_index_.end() || it->pixel_id != pixel) return;
    const uint64_t offset = it->chunk_list_offset;
    for (uint32_t i = 0; i < it->num_chunks; ++i)
        if (offset + i < chunk_lists_.size())
            chunks.insert(chunk_lists_[offset + i]);
}

std::set<uint32_t> MultiFileIndex::chunks_for_cone(double ra, double dec,
                                                   double radius) const {
    std::set<uint32_t> chunks;
    for (uint32_t pixel : multifile::pixels_in_cone(header_.healpix_nside,
                                                    {ra, dec, radius}))
        add_chunks_of(pixel, chunks);
    if (chunks.empty())
        for (uint32_t i = 0; i < header_.total_chunks; ++i) chunks.insert(i);
    return chunks;
}

}  // namespace ioc::gaia
