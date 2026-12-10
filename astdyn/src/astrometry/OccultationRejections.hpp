#ifndef ASTDYN_SRC_ASTROMETRY_OCCULTATION_REJECTIONS_HPP
#define ASTDYN_SRC_ASTROMETRY_OCCULTATION_REJECTIONS_HPP

/**
 * @file OccultationRejections.hpp
 * @brief Filters an occultation candidate must pass (internal).
 */

#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/catalog/CatalogTypes.hpp"

namespace astdyn::astrometry::occultation {

/// True when the event fails a filter of `config`: no observable point of
/// the track, too short, star with a high RUWE, Moon too close or too full,
/// or shadow centre too far from the observer. Checked in this order.
[[nodiscard]] bool is_rejected(const OccultationParameters& params,
                               const catalog::Star& star,
                               const OccultationConfig& config);

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_REJECTIONS_HPP
