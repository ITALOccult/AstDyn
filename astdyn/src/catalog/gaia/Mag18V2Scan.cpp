#include "Mag18V2Scan.hpp"

#include "Mag18V2Constants.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <functional>
#include <astdyn/math/Haversine.hpp>

namespace ioc::gaia::mag18_v2 {

namespace {

double angular_distance_deg(double ra1, double dec1, double ra2,
                            double dec2) {
    return astdyn::math::haversine_rad(
               {(ra2 - ra1) * DEG2RAD, (dec2 - dec1) * DEG2RAD}, dec1 * DEG2RAD,
               dec2 * DEG2RAD) *
           RAD2DEG;
}

bool is_selected(const Mag18RecordV2& record, const MagnitudeCone& cone) {
    if (record.g_mag < cone.mag_min || record.g_mag > cone.mag_max)
        return false;
    return angular_distance_deg(cone.ra, cone.dec, record.ra, record.dec) <=
           cone.radius;
}

const HEALPixIndexEntry* entry_of(const Mag18V2Store& store, uint32_t pixel) {
    const auto& index = store.pixel_index();
    const auto it = std::lower_bound(
        index.begin(), index.end(), pixel,
        [](const HEALPixIndexEntry& entry, uint32_t pix) {
            return entry.pixel_id < pix;
        });
    if (it == index.end() || it->pixel_id != pixel) return nullptr;
    return &*it;
}

/// Calls @p take with each selected record of a pixel until it says stop.
void scan_pixel(Mag18V2Store& store, uint32_t pixel, const MagnitudeCone& cone,
                const std::function<bool(const Mag18RecordV2&)>& take) {
    const HEALPixIndexEntry* entry = entry_of(store, pixel);
    if (!entry) return;
    for (uint32_t i = 0; i < entry->num_stars; ++i) {
        const auto record = store.record(entry->first_star_idx + i);
        if (record && is_selected(*record, cone) && !take(*record)) return;
    }
}

/// Merges a thread's stars; true once the limit is reached.
bool merged(std::vector<GaiaStar>& results,
            const std::vector<GaiaStar>& thread_results, size_t max_results) {
    results.insert(results.end(), thread_results.begin(),
                   thread_results.end());
    return max_results > 0 && results.size() >= max_results;
}

std::vector<GaiaStar> truncated(std::vector<GaiaStar> stars,
                                size_t max_results) {
    if (max_results > 0 && stars.size() > max_results)
        stars.resize(max_results);
    return stars;
}

/// Stars found by this thread in its share of @p pixels, until
/// @p limit_reached is set; call it inside a parallel region.
static std::vector<GaiaStar> stars_of_thread(
    Mag18V2Store& store, const std::vector<uint32_t>& pixels,
    const MagnitudeCone& cone, const std::atomic<bool>& limit_reached) {
    std::vector<GaiaStar> stars;
    const auto take = [&](const Mag18RecordV2& record) {
        stars.push_back(star_of(record));
        return !limit_reached.load();
    };
#pragma omp for schedule(dynamic)
    for (size_t p = 0; p < pixels.size(); ++p)
        if (!limit_reached.load()) scan_pixel(store, pixels[p], cone, take);
    return stars;
}

}  // namespace

GaiaStar star_of(const Mag18RecordV2& record) {
    GaiaStar star;
    star.source_id = record.source_id;
    star.ra = record.ra;
    star.dec = record.dec;
    star.parallax = record.parallax;
    star.pmra = record.pmra;
    star.pmdec = record.pmdec;
    star.phot_g_mean_mag = record.g_mag;
    star.phot_bp_mean_mag = record.bp_mag;
    star.phot_rp_mean_mag = record.rp_mag;
    star.bp_rp = record.bp_rp;
    star.ruwe = record.ruwe;
    return star;
}

std::vector<GaiaStar> scanned_stars(Mag18V2Store& store,
                                    const std::vector<uint32_t>& pixels,
                                    const MagnitudeCone& cone,
                                    size_t max_results) {
    std::vector<GaiaStar> results;
    const auto take = [&](const Mag18RecordV2& record) {
        results.push_back(star_of(record));
        return max_results == 0 || results.size() < max_results;
    };
    for (uint32_t pixel : pixels) {
        scan_pixel(store, pixel, cone, take);
        if (max_results > 0 && results.size() >= max_results) break;
    }
    return results;
}

std::vector<GaiaStar> scanned_stars_in_parallel(
    Mag18V2Store& store, const std::vector<uint32_t>& pixels,
    const MagnitudeCone& cone, size_t max_results) {
    std::vector<GaiaStar> results;
    std::atomic<bool> limit_reached(false);
#pragma omp parallel
    {
        std::vector<GaiaStar> thread_results =
            stars_of_thread(store, pixels, cone, limit_reached);
        if (!thread_results.empty()) {
#pragma omp critical
            if (merged(results, thread_results, max_results))
                limit_reached.store(true);
        }
    }
    return truncated(std::move(results), max_results);
}

size_t counted_stars(Mag18V2Store& store, const std::vector<uint32_t>& pixels,
                     const MagnitudeCone& cone) {
    size_t count = 0;
    const auto take = [&](const Mag18RecordV2&) {
        ++count;
        return true;
    };
    for (uint32_t pixel : pixels) scan_pixel(store, pixel, cone, take);
    return count;
}

}  // namespace ioc::gaia::mag18_v2
