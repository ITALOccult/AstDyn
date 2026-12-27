/**
 * @file GaiaDR3StarData.cpp
 * @brief Designation lookups, error model and photometry of GaiaDR3Catalog:
 * from the star list, the local cache or one archive query per star.
 */

#include "astdyn/catalog/GaiaDR3Catalog.hpp"

#include "GaiaArchiveStars.hpp"
#include "GaiaDR3CatalogImpl.hpp"
#include "GaiaDR3Upstream.hpp"
#include "GaiaStarList.hpp"
#include "StarErrorCache.hpp"
#include "astdyn/io/NetworkPolicy.hpp"

namespace astdyn::catalog {

namespace {

using namespace gaia_dr3;
using UnifiedCatalog = ioc::gaia::UnifiedGaiaCatalog;

StarPhotometry photometry_of(const ioc::gaia::GaiaStar& s) {
    return {s.phot_g_mean_mag, s.phot_bp_mean_mag, s.phot_rp_mean_mag};
}

/// A fixed list is the whole truth: its errors, or none, never the archive.
std::optional<StarAstrometricErrors> listed_errors(
    const std::vector<Star>& stars, int64_t source_id) {
    const Star* star = find_in_list(stars, source_id);
    const bool has_errors =
        star && (star->ra_error_mas > 0.0 || star->pmra_error_mas_yr > 0.0);
    if (!has_errors) return std::nullopt;
    return errors_of(*star);
}

/// What the local cache can hold about a star: how to look it up and store it.
struct CachedQuantity {
    bool (*is_cached)(const StarErrorCache&, int64_t source_id);
    void (*store)(StarErrorCache&, const ioc::gaia::GaiaStar&);
};

const CachedQuantity PHOTOMETRY{
    [](const StarErrorCache& cache, int64_t source_id) {
        return cache.photometry(source_id).has_value();
    },
    [](StarErrorCache& cache, const ioc::gaia::GaiaStar& star) {
        cache.store_photometry(star.source_id, photometry_of(star));
    }};

const CachedQuantity ASTROMETRIC_ERRORS{
    [](const StarErrorCache& cache, int64_t source_id) {
        return cache.errors(source_id).has_value();
    },
    [](StarErrorCache& cache, const ioc::gaia::GaiaStar& star) {
        cache.store_errors(star.source_id, errors_of(star_from_gaia(star)));
    }};

std::vector<int64_t> uncached_source_ids(
    const StarErrorCache& cache, const std::vector<int64_t>& source_ids,
    const CachedQuantity& quantity) {
    std::vector<int64_t> missing;
    for (const auto source_id : source_ids) {
        if (!quantity.is_cached(cache, source_id))
            missing.push_back(source_id);
    }
    return missing;
}

/// Caches @p quantity for the stars that lack it with one archive query;
/// the number of stars cached, zero when the archive does not answer: the
/// caller then asks star by star.
std::size_t prefetch(const std::vector<int64_t>& source_ids,
                     const CachedQuantity& quantity) {
    StarErrorCache cache;
    const auto missing = uncached_source_ids(cache, source_ids, quantity);
    std::size_t cached_count = 0;
    if (missing.empty()) return cached_count;
    try {
        for (const auto& star : archive_stars(missing)) {
            quantity.store(cache, star);
            ++cached_count;
        }
    } catch (const std::exception&) {
        return cached_count;
    }
    return cached_count;
}

}  // namespace

std::optional<Star> GaiaDR3Designations::by_hd(const std::string& hd) const {
    if (impl_->star_list) return std::nullopt;
    return upstream_star([&hd](const UnifiedCatalog& catalog) {
        return catalog.queryByHD(hd);
    });
}

std::optional<Star> GaiaDR3Designations::by_hipparcos(
    const std::string& hip) const {
    if (impl_->star_list) return std::nullopt;
    return upstream_star([&hip](const UnifiedCatalog& catalog) {
        return catalog.queryByHipparcos(hip);
    });
}

std::optional<Star> GaiaDR3Designations::by_tycho2(
    const std::string& tyc) const {
    if (impl_->star_list) return std::nullopt;
    return upstream_star([&tyc](const UnifiedCatalog& catalog) {
        return catalog.queryByTycho2(tyc);
    });
}

std::optional<StarAstrometricErrors> GaiaDR3StarData::fetch_astrometric_errors(
    int64_t source_id) const {
    if (impl_->star_list) return listed_errors(*impl_->star_list, source_id);
    StarErrorCache cache;
    if (auto hit = cache.errors(source_id)) return hit;
    auto archived = archive_star(source_id);
    if (!archived) return std::nullopt;
    StarAstrometricErrors errors = errors_of(star_from_gaia(*archived));
    cache.store_errors(source_id, errors);
    return errors;
}

std::size_t GaiaDR3StarData::prefetch_photometry(
    const std::vector<int64_t>& source_ids) const {
    // A star list carries its own photometry and off line the archive is
    // refused: fetch_photometry never asks it then, so neither do we.
    if (impl_->star_list || io::is_offline_mode()) return 0;
    return prefetch(source_ids, PHOTOMETRY);
}

std::size_t GaiaDR3StarData::prefetch_astrometric_errors(
    const std::vector<int64_t>& source_ids) const {
    if (impl_->star_list || io::is_offline_mode()) return 0;
    return prefetch(source_ids, ASTROMETRIC_ERRORS);
}

std::optional<StarPhotometry> GaiaDR3StarData::fetch_photometry(
    int64_t source_id) const {
    if (impl_->star_list) {
        const Star* star = find_in_list(*impl_->star_list, source_id);
        if (!star) return std::nullopt;
        return StarPhotometry{star->g_mag, star->bp_mag, star->rp_mag};
    }
    StarErrorCache cache;
    auto photometry = cache.photometry(source_id);
    // Off line the archive is never asked: colours are optional (V falls
    // back to G), so a missing one is not a reason to refuse the whole run.
    if (photometry || io::is_offline_mode()) return photometry;
    auto archived = archive_star(source_id);
    if (!archived) return std::nullopt;
    photometry = photometry_of(*archived);
    cache.store_photometry(source_id, *photometry);
    return photometry;
}

}  // namespace astdyn::catalog
