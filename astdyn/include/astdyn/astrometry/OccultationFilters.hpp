#ifndef ASTDYN_ASTROMETRY_OCCULTATION_FILTERS_HPP
#define ASTDYN_ASTROMETRY_OCCULTATION_FILTERS_HPP

#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/catalog/CatalogTypes.hpp"
#include <Eigen/Dense>
#include <optional>

namespace astdyn::astrometry {

/// Star direction used for the event, honouring the user switches: without
/// proper motion the star stays at its Gaia DR3 (J2016.0) place, without
/// parallax it is seen from the solar-system barycentre. The switches existed
/// in the configuration and in the app but were never read.
inline SkyCoord<core::GCRF> star_position_for_config(const catalog::Star& star, time::EpochTDB t,
                                              const std::optional<Eigen::Vector3d>& observer_pos_ssb_m,
                                              const OccultationConfig& config) {
    catalog::Star used = star;
    if (!config.use_proper_motion) {
        used.pm_ra_cosdec = ProperMotion::from_mas_yr(0.0);
        used.pm_dec = ProperMotion::from_mas_yr(0.0);
    }
    return used.predict_at(t, config.use_parallax ? observer_pos_ssb_m : std::nullopt);
}

/// Minimum-duration filter. The duration is known only when the caller passed
/// the diameter: with an unknown duration (0) the filter must not reject the
/// event -- it used to reject every event as soon as min_duration_s > 0.1 on
/// the paths that compute the duration later (the app bridge).
inline bool is_shorter_than_minimum(const OccultationParameters& params, const OccultationConfig& config) {
    const double duration_s = params.max_duration.to_seconds();
    return config.min_duration_s > 0.0 && duration_s > 0.0 && duration_s < config.min_duration_s;
}

} // namespace astdyn::astrometry

#endif // ASTDYN_ASTROMETRY_OCCULTATION_FILTERS_HPP
