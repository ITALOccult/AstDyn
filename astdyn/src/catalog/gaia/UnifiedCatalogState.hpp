#pragma once
/// Configuration, catalogues, names and counters behind UnifiedGaiaCatalog.

#include "UnifiedBackends.hpp"
#include "UnifiedStarNames.hpp"

#include <astdyn/catalog/gaia/unified_gaia_catalog.h>

#include <atomic>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace ioc::gaia {

/// Query counts and the total time spent in cone queries.
struct UnifiedQueryCounters {
    std::atomic<size_t> total_queries{0};
    std::atomic<size_t> total_stars_returned{0};
    std::atomic<double> total_query_time_ms{0.0};

    void add_time(double duration_ms);
};

/// One configured catalogue with its name index.
class UnifiedCatalogState {
public:
    /// Configures from the JSON fields and opens the catalogue; false (with
    /// a message on stderr) for an unknown type or a catalogue that fails.
    bool configure(std::map<std::string, std::string>& fields);

    /// Stars of the cone after the magnitude and parallax filters; errors
    /// are reported on stderr and give no stars.
    std::vector<GaiaStar> cone(const QueryParams& params);

    /// The star with this source_id, with designations from the name index.
    std::optional<GaiaStar> star_by_source_id(uint64_t source_id) const;

    /// A star found by a catalogue designation or a common name.
    std::optional<GaiaStar> star_by_designation(
        unified::Designation kind, const std::string& text) const;

    GaiaCatalogConfig config;
    unified::CatalogBackends backends;
    unified::StarNameIndex names;
    UnifiedQueryCounters counters;

private:
    std::vector<GaiaStar> filtered_cone(const QueryParams& params) const;
};

}  // namespace ioc::gaia
