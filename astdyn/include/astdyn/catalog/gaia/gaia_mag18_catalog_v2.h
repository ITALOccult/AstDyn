/**
 * @file gaia_mag18_catalog_v2.h
 * @brief Reader of the compressed Gaia catalogue, format V2 (one file,
 * zlib chunks, HEALPix NESTED index).
 */
#ifndef GAIA_MAG18_CATALOG_V2_H
#define GAIA_MAG18_CATALOG_V2_H

#include "types.h"
#include <atomic>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include "gaia_mag18_format_v2.h"

namespace ioc {
namespace gaia {

class Mag18V2Store;

/// A cone on the sky with a G magnitude window, degrees and magnitudes.
struct MagnitudeCone {
    double ra;
    double dec;
    double radius;
    double mag_min;
    double mag_max;
};

/// Whether cone scans use OpenMP, and with how many threads.
class Mag18V2Parallelism {
public:
    Mag18V2Parallelism();

    /// Scans large cones in parallel; 0 threads means the OpenMP default.
    void enableParallelProcessing(size_t num_threads = 0);

    /// Scans every cone sequentially, with the default thread count.
    void disableParallelProcessing();

    /// Is parallel scanning enabled?
    bool isParallelEnabled() const { return enabled_.load(); }

    /// Threads used by parallel scans.
    size_t getNumThreads() const { return num_threads_; }

private:
    std::atomic<bool> enabled_;
    size_t num_threads_;
};

/// Header of an open catalogue and its HEALPix pixel geometry.
class Mag18V2Layout {
public:
    /// Stars in the catalogue.
    uint64_t getTotalStars() const { return header_.total_stars; }
    /// Faintest G magnitude.
    double getMagLimit() const { return header_.mag_limit; }
    /// Pixels holding stars.
    uint32_t getNumPixels() const { return header_.num_healpix_pixels; }
    /// Compressed chunks.
    uint64_t getNumChunks() const { return header_.total_chunks; }

    /// NESTED pixel containing (ra, dec), degrees.
    uint32_t getHEALPixPixel(double ra, double dec) const;

    /// Pixels whose centre is within the cone plus 1.5 pixel sizes.
    std::vector<uint32_t> getPixelsInCone(double ra, double dec,
                                          double radius) const;

protected:
    Mag18CatalogHeaderV2 header_{};
};

/** @brief Opening and closing of the catalogue and its raw records. */
class Mag18V2Access : public Mag18V2Parallelism, public Mag18V2Layout {
public:
    Mag18V2Access();
    /// Opens @p catalog_path; throws std::runtime_error when it cannot.
    explicit Mag18V2Access(const std::string& catalog_path);
    ~Mag18V2Access();

    /**
     * @brief Open and load catalog with indices
     */
    bool open(const std::string& catalog_path);

    /**
     * @brief Close catalog and free resources (the header stays readable)
     */
    void close();

    /// Full record (with errors and observation counts) by source_id.
    std::optional<Mag18RecordV2> getExtendedRecord(uint64_t source_id);

protected:
    std::unique_ptr<Mag18V2Store> store_;
};

/**
 * @brief Gaia Mag18 Catalog V2 Reader with spatial indexing
 * @deprecated Use UnifiedGaiaCatalog with "compressed_v2" configuration
 * instead.
 */
class [[deprecated("Use UnifiedGaiaCatalog instead")]] Mag18CatalogV2
    : public Mag18V2Access {
public:
    using Mag18V2Access::Mag18V2Access;

    /// Star by Gaia source_id (binary search: the file is sorted by it).
    std::optional<GaiaStar> queryBySourceId(uint64_t source_id);

    /// Stars within @p radius degrees; 0 results means no limit.
    std::vector<GaiaStar> queryCone(double ra, double dec, double radius,
                                    size_t max_results = 0);

    /// Stars in the cone with G in [mag_min, mag_max].
    std::vector<GaiaStar> queryConeWithMagnitude(const MagnitudeCone& cone,
                                                 size_t max_results = 0);

    /// The @p num_stars brightest stars in the cone, brightest first.
    std::vector<GaiaStar> queryBrightest(double ra, double dec, double radius,
                                         size_t num_stars);

    /// Stars within the cone.
    size_t countInCone(double ra, double dec, double radius);
};

}  // namespace gaia
}  // namespace ioc

#endif  // GAIA_MAG18_CATALOG_V2_H
