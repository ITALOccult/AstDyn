#ifndef ASTDYN_SRC_ASTROMETRY_OCCULTATION_BODY_SEARCH_HPP
#define ASTDYN_SRC_ASTROMETRY_OCCULTATION_BODY_SEARCH_HPP

/**
 * @file OccultationBodySearch.hpp
 * @brief Occultation searches over bodies whose path is already available
 *        as Chebyshev segments: a managed set of asteroids, or the bodies of
 *        an SPK kernel (internal to OccultationLogic).
 */

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/astrometry/ChebyshevEphemerisManager.hpp"
#include "astdyn/astrometry/OccultationLogic.hpp"

#include <string>
#include <vector>

namespace astdyn::astrometry::occultation {

/// Candidates of every managed body, body after body; bodies outside the
/// diameter limits are skipped before their paths are searched.
[[nodiscard]] std::vector<OccultationCandidate> search_managed_bodies(
    const ManagedBodiesSearch& search, const AstDynEngine& engine);

/// Candidates grouped by star: several bodies (e.g. the moons of a system)
/// can occult the same star. Empty when the kernel or an id is unusable.
[[nodiscard]] std::vector<OccultationSystemCandidate> search_system(
    const SpkSystemSearch& search, const AstDynEngine& engine);

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_BODY_SEARCH_HPP
