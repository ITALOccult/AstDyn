#include "UnifiedCatalogState.hpp"

#include <astdyn/catalog/gaia/gaia_sqlite_catalog.h>

#include <algorithm>
#include <chrono>
#include <iostream>

namespace ioc::gaia {

namespace {

template <class Rejected>
void drop_stars(std::vector<GaiaStar>& stars, Rejected is_rejected) {
    stars.erase(std::remove_if(stars.begin(), stars.end(), is_rejected),
                stars.end());
}

/// Adds the time from its construction to its destruction to the counters.
class QueryTimer {
public:
    explicit QueryTimer(UnifiedQueryCounters& counters)
        : counters_(counters), start_(Clock::now()) {}
    ~QueryTimer() {
        using std::chrono::milliseconds;
        const auto elapsed =
            std::chrono::duration_cast<milliseconds>(Clock::now() - start_);
        counters_.add_time(elapsed.count());
    }

private:
    using Clock = std::chrono::high_resolution_clock;
    UnifiedQueryCounters& counters_;
    Clock::time_point start_;
};

}  // namespace

void UnifiedQueryCounters::add_time(double duration_ms) {
    double old_time = total_query_time_ms.load();
    while (!total_query_time_ms.compare_exchange_weak(
        old_time, old_time + duration_ms)) {
        // another thread added its time first: retry with the new total
    }
}

std::vector<GaiaStar> UnifiedCatalogState::filtered_cone(
    const QueryParams& params) const {
    auto stars = unified::backend_cone(backends, config.catalog_type, params);
    if (params.max_magnitude > 0) {
        drop_stars(stars, [&](const GaiaStar& star) {
            return star.phot_g_mean_mag > params.max_magnitude;
        });
    }
    if (params.min_parallax >= 0) {
        drop_stars(stars, [&](const GaiaStar& star) {
            return star.parallax < params.min_parallax;
        });
    }
    return stars;
}

std::vector<GaiaStar> UnifiedCatalogState::cone(const QueryParams& params) {
    const QueryTimer timer(counters);
    counters.total_queries++;
    std::vector<GaiaStar> stars;
    try {
        stars = filtered_cone(params);
    } catch (const std::exception& error) {
        std::cerr << "Query failed: " << error.what() << std::endl;
    }

    counters.total_stars_returned += stars.size();
    return stars;
}

std::optional<GaiaStar> UnifiedCatalogState::star_by_source_id(
    uint64_t source_id) const {
    auto star =
        unified::backend_source_id(backends, config.catalog_type, source_id);
    if (star) names.complete_designations(*star, source_id);
    return star;
}

std::optional<GaiaStar> UnifiedCatalogState::star_by_designation(
    unified::Designation kind, const std::string& text) const {
    if (config.catalog_type == GaiaCatalogConfig::CatalogType::SQLITE_DR3 &&
        backends.sqlite) {
        auto star = backends.sqlite->queryByDesignation(
            unified::designation_key(kind), text);
        if (star) return star;
    }
    if (!names.is_loaded()) return std::nullopt;
    auto source_id = names.source_id_of(kind, text);
    if (!source_id) return std::nullopt;
    return star_by_source_id(*source_id);
}

}  // namespace ioc::gaia
