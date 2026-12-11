#include "GaiaArchiveStars.hpp"

#include "astdyn/io/NetworkPolicy.hpp"

// GaiaClient is deprecated in favour of UnifiedGaiaCatalog, but it is the
// direct route to a per-source_id online query for the error model; the
// unified layer does not expose one. Use is contained to this file.
#ifdef __clang__
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
#endif
#include <astdyn/catalog/gaia/gaia_client.h>

namespace astdyn::catalog::gaia_dr3 {

std::vector<ioc::gaia::GaiaStar> archive_stars(
    const std::vector<int64_t>& source_ids) {
    ioc::gaia::GaiaClient client(ioc::gaia::GaiaRelease::DR3);
    return client.queryBySourceIds(source_ids);
}

std::optional<ioc::gaia::GaiaStar> archive_star(int64_t source_id) {
    try {
        auto rows = archive_stars({source_id});
        if (rows.empty()) return std::nullopt;
        return rows.front();
    } catch (const io::OfflineModeError&) {
        throw;
    } catch (const std::exception&) {
        return std::nullopt;  // off line and not cached: honest failure
    }
}

}  // namespace astdyn::catalog::gaia_dr3

#ifdef __clang__
#pragma clang diagnostic pop
#endif
