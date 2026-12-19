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
 * its instant. With an ephemeris the light deflection by the Sun (as the
 * configuration's model says) and the Gaia bright-star frame rotation are
 * applied too.
 */
/// The deflection seen at the Earth's centre: what bends both rays. The
/// star's G magnitude matters only to the empirical `owc` model.
struct DeflectionGeometry {
    Eigen::Vector3d star_direction;
    Eigen::Vector3d earth_to_sun_m;
    double asteroid_distance_m;
    double star_g_mag = 0.0;
};

/**
 * @brief Star direction moved so that, against the undeflected asteroid,
 * the geometry is the one the model gives.
 *
 * `star` bends the star as a source at infinity; `differential` takes back
 * the asteroid's own, smaller deflection (a source at its distance), the
 * only part that moves the shadow; `none` leaves the star where it is;
 * `owc` bends the star by the share OccultWatcher's stars carry.
 */
[[nodiscard]] Eigen::Vector3d deflected_star_direction(
    const DeflectionGeometry& geometry, LightDeflectionModel model);

/// Everything the corrections of a star place need besides the place: the
/// star's magnitude, the epoch, the Sun seen from the Earth's centre, the
/// asteroid's distance (differential model) and the switches.
struct PlaceCorrectionInputs {
    double g_mag;
    double mjd_tdb;
    Eigen::Vector3d earth_to_sun_m;
    double asteroid_distance_m;
    const star::StarAnalysisOptions& options;
};

/**
 * @brief The star place with the light deflection and the Gaia bright-star
 * frame rotation the options ask for.
 *
 * Shared by the predictions and by star::analyze, so that the analysis
 * reports the very place the prediction uses.
 */
[[nodiscard]] SkyCoord<core::GCRF> corrected_place(
    const SkyCoord<core::GCRF>& sky, const PlaceCorrectionInputs& inputs);

/// The event the star is placed for: the asteroid's distance sets how much
/// of the star's light deflection the differential model takes back.
struct StarEvent {
    time::EpochTDB t_ca;
    physics::Distance asteroid_distance;
    const OccultationConfig& config;
};

[[nodiscard]] SkyCoord<core::GCRF> star_at_event(const catalog::Star& star,
                                                 const StarEvent& event,
                                                 const AstDynEngine& engine);

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_STAR_PLACE_HPP
