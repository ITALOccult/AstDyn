#pragma once
/// Per-source_id queries to the Gaia archive for the error model and colours.

#include <astdyn/catalog/gaia/types.h>

#include <cstdint>
#include <optional>
#include <vector>

namespace astdyn::catalog::gaia_dr3 {

/// The archive rows of these sources; throws on network errors and in
/// off-line mode.
std::vector<ioc::gaia::GaiaStar> archive_stars(
    const std::vector<int64_t>& source_ids);

/// The archive row of one source; nothing when the archive does not answer
/// or has no such source, or has just failed (GaiaArchiveRest). Off-line
/// mode still throws OfflineModeError.
std::optional<ioc::gaia::GaiaStar> archive_star(int64_t source_id);

}  // namespace astdyn::catalog::gaia_dr3
