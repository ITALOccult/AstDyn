#ifndef ASTDYN_SRC_ASTROMETRY_OCCULTATION_CANDIDATES_HPP
#define ASTDYN_SRC_ASTROMETRY_OCCULTATION_CANDIDATES_HPP

/**
 * @file OccultationCandidates.hpp
 * @brief Closest approaches of a star to a body in one Chebyshev segment,
 *        turned into filtered occultation candidates (internal).
 */

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/catalog/CatalogTypes.hpp"

#include <string>
#include <vector>

namespace astdyn::astrometry::occultation {

/// Search settings shared by every star of a body.
struct CandidateSearch {
    const OccultationConfig& config;
    const AstDynEngine& engine;
    double t_start_jd;
    double t_end_jd;
    /// Occulting body's diameter, needed for the maximum duration. Zero
    /// leaves max_duration at zero, which the duration filter reads as
    /// unknown: pass it whenever it is known.
    double diameter_km;
};

/// Radius of the star cone around a segment: the configured shadow distance
/// times `margin`, seen at the body's distance at `jd`.
[[nodiscard]] Angle search_cone(const catalog::ChebyshevSegment& segment,
                                double jd, const OccultationConfig& config,
                                double margin);

/// Appends to `results` the closest approaches of `star` in `segment` that
/// pass every filter. Their asteroid id is left empty for the caller.
void append_candidates(std::vector<OccultationCandidate>& results,
                       const catalog::ChebyshevSegment& segment,
                       const catalog::Star& star,
                       const CandidateSearch& search);

/// Gives `asteroid_id` to every candidate that has no id yet.
void name_unnamed(std::vector<OccultationCandidate>& candidates,
                  const std::string& asteroid_id);

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_CANDIDATES_HPP
