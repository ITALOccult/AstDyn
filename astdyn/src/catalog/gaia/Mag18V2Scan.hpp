#pragma once
/// Cone scans over the pixels of a Mag18 V2 catalogue.

#include "Mag18V2Store.hpp"

#include <astdyn/catalog/gaia/gaia_mag18_catalog_v2.h>

#include <limits>
#include <vector>

namespace ioc::gaia::mag18_v2 {

/// A cone with no magnitude window.
inline MagnitudeCone plain_cone(double ra, double dec, double radius) {
    return {ra, dec, radius, -std::numeric_limits<double>::infinity(),
            std::numeric_limits<double>::infinity()};
}

/// The catalogue star of a record (without errors and counts).
GaiaStar star_of(const Mag18RecordV2& record);

/// Stars of @p pixels in the cone, pixel by pixel; stops at
/// @p max_results (0: no limit).
std::vector<GaiaStar> scanned_stars(Mag18V2Store& store,
                                    const std::vector<uint32_t>& pixels,
                                    const MagnitudeCone& cone,
                                    size_t max_results);

/// The same with OpenMP over the pixels: order and, with a limit, the
/// subset returned depend on the threads.
std::vector<GaiaStar> scanned_stars_in_parallel(
    Mag18V2Store& store, const std::vector<uint32_t>& pixels,
    const MagnitudeCone& cone, size_t max_results);

/// Number of stars of @p pixels in the cone.
size_t counted_stars(Mag18V2Store& store, const std::vector<uint32_t>& pixels,
                     const MagnitudeCone& cone);

}  // namespace ioc::gaia::mag18_v2
