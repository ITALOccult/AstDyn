#include "OccultationRejections.hpp"

#include "astdyn/astrometry/OccultationFilters.hpp"
#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/core/Constants.hpp"

#include "OccultationDebug.hpp"
#include "OccultationTrack.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>

namespace astdyn::astrometry::occultation {

namespace {

using Rejection = bool (*)(const OccultationParameters&, const catalog::Star&,
                           const OccultationConfig&);

/// An event is rejected only when it is daytime along the WHOLE useful
/// track: the centre can be in full daylight while the tail is observable.
bool is_never_observable(const OccultationParameters& params,
                         const catalog::Star&,
                         const OccultationConfig& config) {
    if (!config.filter_daylight ||
        is_track_observable(
            params, {config.min_sun_altitude, config.min_object_altitude}))
        return false;
    if (is_debug_enabled())
        std::cerr << "[DBG]       SCARTATO: giorno (sole alt="
                  << params.sun_altitude.to_deg() << " > "
                  << config.min_sun_altitude << ")\n";
    return true;
}

bool is_too_short(const OccultationParameters& params, const catalog::Star&,
                  const OccultationConfig& config) {
    if (!is_shorter_than_minimum(params, config)) return false;
    if (is_debug_enabled())
        std::cerr << "[DBG]       SCARTATO: durata "
                  << params.max_duration.to_seconds() << "s < "
                  << config.min_duration_s << "s\n";
    return true;
}

/// Gaia astrometric quality (RUWE).
bool is_poor_astrometry(const OccultationParameters&, const catalog::Star& star,
                        const OccultationConfig& config) {
    if (!(star.ruwe > config.max_gaia_ruwe)) return false;
    if (is_debug_enabled())
        std::cerr << "[DBG]       SCARTATO: RUWE " << star.ruwe << " > "
                  << config.max_gaia_ruwe << "\n";
    return true;
}

bool is_moon_too_close(const OccultationParameters& params,
                       const catalog::Star&, const OccultationConfig& config) {
    if (!(params.moon_dist.to_deg() < config.min_moon_dist)) return false;
    if (is_debug_enabled())
        std::cerr << "[DBG]       SCARTATO: Luna a "
                  << params.moon_dist.to_deg() << " deg < "
                  << config.min_moon_dist << "\n";
    return true;
}

bool is_moon_too_full(const OccultationParameters& params, const catalog::Star&,
                      const OccultationConfig& config) {
    if (!(params.moon_phase > config.max_moon_phase + MOON_PHASE_TOLERANCE))
        return false;
    if (is_debug_enabled())
        std::cerr << "[DBG]       SCARTATO: fase Luna " << params.moon_phase
                  << " > " << config.max_moon_phase << "\n";
    return true;
}

/// Great-circle distance from the shadow centre to the observer.
bool is_far_from_observer(const OccultationParameters& params,
                          const catalog::Star&,
                          const OccultationConfig& config) {
    if (!(config.max_obs_dist_km > 1.0)) return false;
    const double phi1 = config.obs_lat * constants::DEG_TO_RAD;
    const double phi2 = params.center_lat.to_rad();
    const double dlam =
        (params.center_lon.to_deg() - config.obs_lon) * constants::DEG_TO_RAD;
    const double d_rad =
        std::acos(std::sin(phi1) * std::sin(phi2) +
                  std::cos(phi1) * std::cos(phi2) * std::cos(dlam));
    return d_rad * PROXIMITY_EARTH_RADIUS_KM > config.max_obs_dist_km;
}

constexpr std::array REJECTIONS{&is_never_observable, &is_too_short,
                                &is_poor_astrometry,  &is_moon_too_close,
                                &is_moon_too_full,    &is_far_from_observer};

}  // namespace

bool is_rejected(const OccultationParameters& params, const catalog::Star& star,
                 const OccultationConfig& config) {
    return std::any_of(
        REJECTIONS.begin(), REJECTIONS.end(),
        [&](Rejection rejection) { return rejection(params, star, config); });
}

}  // namespace astdyn::astrometry::occultation
