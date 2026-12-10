#ifndef ASTDYN_SRC_ASTROMETRY_OCCULTATION_TRACK_HPP
#define ASTDYN_SRC_ASTROMETRY_OCCULTATION_TRACK_HPP

/**
 * @file OccultationTrack.hpp
 * @brief Observability of the shadow track on the Earth (internal to
 *        OccultationLogic).
 */

#include "astdyn/astrometry/OccultationLogic.hpp"

namespace astdyn::astrometry::occultation {

/// Limits that make a point of the track observable.
struct ObservabilityLimits {
    double max_sun_alt_deg;
    double min_star_alt_deg;
};

/**
 * @brief Is there a point of the track where the event can be observed:
 *        shadow on the Earth, star above the minimum altitude, Sun below the
 *        maximum one?
 *
 * Looking at the Sun alone, at three points, a shadow axis that misses the
 * Earth by 1.5 radii (still inside max_shadow_dist) was judged at a "centre"
 * not on the Earth at all, and 54 events of (3830) within 5 deg of the Sun
 * survived. A track also often crosses the terminator -- (4769) Castalia was
 * observable only at its tail -- hence the sampling.
 */
[[nodiscard]] bool is_track_observable(const OccultationParameters& params,
                                       const ObservabilityLimits& limits);

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_TRACK_HPP
