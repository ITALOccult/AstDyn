#include "OccultationStarPlace.hpp"

#include "astdyn/astrometry/AstrometricCorrections.hpp"
#include "astdyn/astrometry/OccultationFilters.hpp"
#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/ephemeris/CelestialBody.hpp"
#include "astdyn/star/StarAnalysisConstants.hpp"

#include "OccultationGeometry.hpp"
#include "astdyn/math/CosSin.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::astrometry::occultation {

namespace {

using ephemeris::CelestialBody;

const GaiaFrameSpin& frame_spin(double g_mag) {
    for (std::size_t i = 0; i + 1 < GAIA_FRAME_SPIN_ROWS; ++i) {
        if (g_mag < GAIA_FRAME_SPINS[i].upper_mag) return GAIA_FRAME_SPINS[i];
    }
    return GAIA_FRAME_SPINS.back();
}

Eigen::Vector3d star_shift(const DeflectionGeometry& g) {
    return deflessione_relativistica(
               g.star_direction * STAR_DEFLECTION_DISTANCE_M, g.earth_to_sun_m)
               .normalized() -
           g.star_direction;
}

/// The asteroid lies within arcseconds of the star at the event: its
/// position is the star direction at the asteroid's distance.
Eigen::Vector3d asteroid_shift(const DeflectionGeometry& g) {
    return deflected_finite_source(g.star_direction * g.asteroid_distance_m,
                                   g.earth_to_sun_m) -
           g.star_direction;
}

double arcsec_to_rad(double arcsec) {
    return arcsec / ARCSEC_PER_DEGREE * constants::PI / DEGREES_PER_HALF_TURN;
}

/// Zero when the options leave the rotation out: adding a zero leaves the
/// place bit for bit as it was.
FrameOffsetArcsec wanted_frame_offset(const SkyCoord<core::GCRF>& sky,
                                      const PlaceCorrectionInputs& in) {
    if (!in.options.rotation_correction) return {0.0, 0.0};
    const double years =
        (in.mjd_tdb - GAIA_FRAME_EPOCH_MJD) / constants::DAYS_PER_YEAR;
    return gaia_frame_offset(
        {sky.ra().to_rad(), sky.dec().to_rad(), in.g_mag}, years);
}

SkyCoord<core::GCRF> offset_place(const Eigen::Vector3d& direction,
                                  const FrameOffsetArcsec& offset) {
    double ra_rad = std::atan2(direction.y(), direction.x());
    if (ra_rad < 0.0) ra_rad += constants::TWO_PI;
    double dec_rad = std::asin(std::clamp(direction.z(), -1.0, 1.0));
    ra_rad += arcsec_to_rad(offset.d_ra) / std::cos(dec_rad);
    dec_rad += arcsec_to_rad(offset.d_dec);
    return SkyCoord<core::GCRF>::from_rad(ra_rad, dec_rad);
}

double owc_deflection_share(double g_mag) {
    return g_mag < star::OWC_BRIGHT_LIMIT_MAG
               ? star::OWC_DEFLECTION_SHARE_BRIGHT
               : star::OWC_DEFLECTION_SHARE_FAINT;
}

}  // namespace

Eigen::Vector3d deflected_star_direction(const DeflectionGeometry& g,
                          LightDeflectionModel model) {
    switch (model) {
        case LightDeflectionModel::none:
            return g.star_direction;
        case LightDeflectionModel::differential:
        case LightDeflectionModel::occult:
            return (g.star_direction + star_shift(g) - asteroid_shift(g))
                .normalized();
        case LightDeflectionModel::owc:
            return (g.star_direction +
                    owc_deflection_share(g.star_g_mag) * star_shift(g))
                .normalized();
        case LightDeflectionModel::star:
            break;
    }
    return (g.star_direction + star_shift(g)).normalized();
}

FrameOffsetArcsec gaia_frame_offset(const BrightStar& star,
                                    double years_since_2016) {
    if (star.g_mag >= GAIA_FRAME_FAINT_LIMIT_MAG || star.g_mag < 0.0)
        return {0.0, 0.0};
    const auto& w = frame_spin(star.g_mag);
    const auto dec = math::cos_sin(star.dec_rad);
    const auto ra = math::cos_sin(star.ra_rad);
    const double a = (-dec.sin * ra.cos * w.omega_x -
                      dec.sin * ra.sin * w.omega_y + dec.cos * w.omega_z) /
                     MICRO_PER_MILLI;
    const double b =
        (ra.sin * w.omega_x - ra.cos * w.omega_y) / MICRO_PER_MILLI;
    return {-years_since_2016 * a / MICRO_PER_MILLI,
            -years_since_2016 * b / MICRO_PER_MILLI};
}

SkyCoord<core::GCRF> corrected_place(const SkyCoord<core::GCRF>& sky,
                                     const PlaceCorrectionInputs& inputs) {
    const auto offset = wanted_frame_offset(sky, inputs);
    const DeflectionGeometry geometry{
        unit_vector(sky.ra().to_rad(), sky.dec().to_rad()),
        inputs.earth_to_sun_m, inputs.asteroid_distance_m, inputs.g_mag};
    return offset_place(
        deflected_star_direction(geometry, inputs.options.light_deflection),
        offset);
}

SkyCoord<core::GCRF> star_at_event(const catalog::Star& star,
                                   const StarEvent& event,
                                   const AstDynEngine& engine) {
    const auto ephem = engine.getEphemeris();
    if (!ephem)
        return star_position_for_config(star, event.t_ca, std::nullopt,
                                        event.config);
    const Eigen::Vector3d earth_m =
        ephem->getState(CelestialBody::EARTH, event.t_ca)
            .position.to_eigen_si();
    const Eigen::Vector3d sun_m =
        ephem->getState(CelestialBody::SUN, event.t_ca).position.to_eigen_si();
    const auto sky =
        star_position_for_config(star, event.t_ca, earth_m, event.config);
    return corrected_place(
        sky, {star.g_mag, event.t_ca.mjd(), sun_m - earth_m,
              event.asteroid_distance.to_m(), event.config.star_options});
}

}  // namespace astdyn::astrometry::occultation
