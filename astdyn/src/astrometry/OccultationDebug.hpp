#ifndef ASTDYN_SRC_ASTROMETRY_OCCULTATION_DEBUG_HPP
#define ASTDYN_SRC_ASTROMETRY_OCCULTATION_DEBUG_HPP

/**
 * @file OccultationDebug.hpp
 * @brief Switch of the occultation search diagnostics (internal).
 */

#include <cstdlib>

namespace astdyn::astrometry::occultation {

/// Diagnostics of the occultation search: set ASTDYN_OCC_DEBUG=1.
inline bool is_debug_enabled() {
    static const bool is_on = (std::getenv("ASTDYN_OCC_DEBUG") != nullptr);
    return is_on;
}

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_DEBUG_HPP
