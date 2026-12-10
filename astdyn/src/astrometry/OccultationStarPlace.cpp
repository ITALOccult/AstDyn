#include "OccultationStarPlace.hpp"

#include "astdyn/astrometry/AstrometricCorrections.hpp"
#include "astdyn/astrometry/OccultationFilters.hpp"
#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/ephemeris/CelestialBody.hpp"

#include "OccultationGeometry.hpp"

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

/// Star direction bent by the Sun's gravitational field.
Eigen::Vector3d deflected(const SkyCoord<core::GCRF>& sky, time::EpochTDB t,
                          const ephemeris::PlanetaryEphemeris& ephem) {
    const auto sun = ephem.getState(CelestialBody::SUN, t);
    const auto earth = ephem.getState(CelestialBody::EARTH, t);
    const Eigen::Vector3d observer_sun =
        sun.position.to_eigen_si() - earth.position.to_eigen_si();
    const Eigen::Vector3d u =
        unit_vector(sky.ra().to_rad(), sky.dec().to_rad());
    return deflessione_relativistica(u * STAR_DEFLECTION_DISTANCE_M,
                                     observer_sun)
        .normalized();
}

double arcsec_to_rad(double arcsec) {
    return arcsec / ARCSEC_PER_DEGREE * constants::PI / DEGREES_PER_HALF_TURN;
}

SkyCoord<core::GCRF> corrected_place(const SkyCoord<core::GCRF>& sky,
                                     const catalog::Star& star,
                                     time::EpochTDB t_ca,
                                     const ephemeris::PlanetaryEphemeris& eph) {
    const double years =
        (t_ca.mjd() - GAIA_FRAME_EPOCH_MJD) / constants::DAYS_PER_YEAR;
    const auto offset = gaia_frame_offset(
        {sky.ra().to_rad(), sky.dec().to_rad(), star.g_mag}, years);
    const Eigen::Vector3d defl = deflected(sky, t_ca, eph);
    double ra_rad = std::atan2(defl.y(), defl.x());
    if (ra_rad < 0.0) ra_rad += constants::TWO_PI;
    double dec_rad = std::asin(std::clamp(defl.z(), -1.0, 1.0));
    ra_rad += arcsec_to_rad(offset.d_ra) / std::cos(dec_rad);
    dec_rad += arcsec_to_rad(offset.d_dec);
    return SkyCoord<core::GCRF>::from_rad(ra_rad, dec_rad);
}

}  // namespace

FrameOffsetArcsec gaia_frame_offset(const BrightStar& star,
                                    double years_since_2016) {
    if (star.g_mag >= GAIA_FRAME_FAINT_LIMIT_MAG || star.g_mag < 0.0)
        return {0.0, 0.0};
    const auto& w = frame_spin(star.g_mag);
    const double sd = std::sin(star.dec_rad), cd = std::cos(star.dec_rad);
    const double sa = std::sin(star.ra_rad), ca = std::cos(star.ra_rad);
    const double a =
        (-sd * ca * w.omega_x - sd * sa * w.omega_y + cd * w.omega_z) /
        MICRO_PER_MILLI;
    const double b = (sa * w.omega_x - ca * w.omega_y) / MICRO_PER_MILLI;
    return {-years_since_2016 * a / MICRO_PER_MILLI,
            -years_since_2016 * b / MICRO_PER_MILLI};
}

SkyCoord<core::GCRF> star_at_event(const catalog::Star& star,
                                   time::EpochTDB t_ca,
                                   const OccultationConfig& config,
                                   const AstDynEngine& engine) {
    const auto ephem = engine.getEphemeris();
    if (!ephem)
        return star_position_for_config(star, t_ca, std::nullopt, config);
    const auto sky = star_position_for_config(
        star, t_ca,
        ephem->getState(CelestialBody::EARTH, t_ca).position.to_eigen_si(),
        config);
    return corrected_place(sky, star, t_ca, *ephem);
}

}  // namespace astdyn::astrometry::occultation
