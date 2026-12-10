#ifndef ASTDYN_SRC_ASTROMETRY_OCCULTATION_SKY_HPP
#define ASTDYN_SRC_ASTROMETRY_OCCULTATION_SKY_HPP

/**
 * @file OccultationSky.hpp
 * @brief Parameters of an occultation at its closest approach: geometry,
 *        place on the Earth, Sun and Moon (internal to OccultationLogic).
 */

#include "OccultationGeometry.hpp"

#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"

namespace astdyn::astrometry::occultation {

/// Every parameter of the event at t_ca that needs no orbit covariance.
/// Without an ephemeris only the fundamental-plane quantities are filled.
[[nodiscard]] OccultationParameters event_parameters(
    const EventDirections& event, const time::EpochTDB& t_ca,
    const ephemeris::PlanetaryEphemeris* ephem);

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_SKY_HPP
