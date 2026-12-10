#ifndef ASTDYN_SRC_ASTROMETRY_OCCULTATION_STAR_PLACE_HPP
#define ASTDYN_SRC_ASTROMETRY_OCCULTATION_STAR_PLACE_HPP

/**
 * @file OccultationStarPlace.hpp
 * @brief Place of the occulted star at the event (internal to
 *        OccultationLogic).
 */

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/catalog/CatalogTypes.hpp"

namespace astdyn::astrometry::occultation {

/// Offset of a bright star's place due to the Gaia DR3 frame spin, arcsec.
struct FrameOffsetArcsec {
    double d_ra;
    double d_dec;
};

/// Direction (radians) and G magnitude of the star the offset applies to.
struct BrightStar {
    double ra_rad;
    double dec_rad;
    double g_mag;
};

/**
 * @brief Rotation of the Gaia DR3 frame for bright stars.
 *
 * Gaia measures the stars brighter than magnitude 13 in a different
 * instrumental regime, and their reference frame slowly spins with respect
 * to the catalogue's. The spin depends on the magnitude; the offset grows
 * with the time elapsed since 2016.0. Zero outside 0 <= G < 13.
 */
[[nodiscard]] FrameOffsetArcsec gaia_frame_offset(const BrightStar& star,
                                                  double years_since_2016);

/**
 * @brief The star as seen from the EARTH at t_ca, not from the barycentre.
 *
 * Without the observer `predict_at` leaves out the annual parallax: small
 * for a 2 mas parallax, but it enters the closest-approach search and moves
 * its instant. With an ephemeris the light deflection by the Sun and the
 * Gaia bright-star frame rotation are applied too.
 */
[[nodiscard]] SkyCoord<core::GCRF> star_at_event(
    const catalog::Star& star, time::EpochTDB t_ca,
    const OccultationConfig& config, const AstDynEngine& engine);

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_STAR_PLACE_HPP
