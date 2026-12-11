#pragma once
/// metadata.dat of a multi-file V2 catalogue: header, pixel index and the
/// chunks holding each pixel.

#include <astdyn/catalog/gaia/gaia_mag18_format_v2.h>

#include <cstdint>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace ioc::gaia {

class MultiFileIndex {
public:
    /// Reads metadata.dat of @p catalog_dir; reports on std::cerr and
    /// returns nullopt when it cannot.
    static std::optional<MultiFileIndex> loaded(
        const std::string& catalog_dir);

    const Mag18CatalogHeaderV2& header() const { return header_; }

    /// Chunks holding the pixels met by the cone (ra, dec, radius), or
    /// every chunk when none is found.
    std::set<uint32_t> chunks_for_cone(double ra, double dec,
                                       double radius) const;

private:
    MultiFileIndex() = default;
    bool read(std::istream& file);
    void add_chunks_of(uint32_t pixel, std::set<uint32_t>& chunks) const;

    Mag18CatalogHeaderV2 header_{};
    std::vector<PixelChunkEntry> pixel_index_;
    std::vector<uint32_t> chunk_lists_;
};

}  // namespace ioc::gaia
