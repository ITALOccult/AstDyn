#include "OccultationSky.hpp"

#include "astdyn/astrometry/AstrometricCorrections.hpp"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/ephemeris/CelestialBody.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::astrometry::occultation {

namespace {

using ephemeris::CelestialBody;

double clamped_asin(double x) { return std::asin(std::clamp(x, -1.0, 1.0)); }

double clamped_acos(double x) { return std::acos(std::clamp(x, -1.0, 1.0)); }

/// Heliocentric distance and Sun-object-Earth phase angle, for the HG
/// magnitude. Both the ephemeris and the body's place are equatorial, so the
/// geocentric vector adds to the Earth's position without any rotation.
void set_heliocentric_geometry(OccultationParameters& params,
                               const AsteroidSighting& asteroid,
                               const ephemeris::PlanetaryEphemeris& ephem) {
    const auto earth = ephem.getState(CelestialBody::EARTH, params.t_ca);
    const Eigen::Vector3d rho =
        asteroid.distance.to_m() *
        unit_vector(asteroid.place.ra.to_rad(), asteroid.place.dec.to_rad());
    const Eigen::Vector3d r_helio = earth.position.to_eigen_si() + rho;
    params.heliocentric_distance = physics::Distance::from_m(r_helio.norm());
    // At the object, between the directions to the Sun and to the Earth.
    params.phase_angle = Angle::from_rad(
        clamped_acos((-r_helio).normalized().dot((-rho).normalized())));
}

/// The star as seen from the moving Earth: the annual aberration produced by
/// the Earth's barycentric velocity is up to 20.5".
void set_apparent_star(OccultationParameters& params, const SkyDirection& star,
                       const ephemeris::PlanetaryEphemeris& ephem) {
    const Eigen::Vector3d astrometric =
        unit_vector(star.ra.to_rad(), star.dec.to_rad());
    const Eigen::Vector3d earth_vel_m_s =
        ephem.getProvider()
            ->getVelocity(CelestialBody::EARTH, params.t_ca)
            .to_eigen_si();
    const Eigen::Vector3d apparent =
        aberrazione_differenziale(astrometric, earth_vel_m_s).normalized();
    double ra = std::atan2(apparent.y(), apparent.x());
    if (ra < 0.0) ra += constants::TWO_PI;
    params.star_ra_apparent = RightAscension::from_rad(ra);
    params.star_dec_apparent =
        Declination::from_rad(clamped_asin(apparent.z()));
    params.has_apparent_star = true;
}

/// The shadow centre is where the star-asteroid axis meets the Earth,
/// displaced from the sub-asteroid point by the impact parameter. The
/// sub-star point (star at the zenith) is the fundamental-plane reference
/// Occult4 reports in <Earth>; its latitude is GEOCENTRIC, which is why it
/// equals the star's apparent declination, as Occult4 publishes.
void set_shadow_centre(OccultationParameters& params) {
    const time::EpochUTC t = time::to_utc(params.t_ca);
    const time::EpochTT tt = time::to_tt(t);
    const time::EpochUT1 ut1 = time::to_ut1(t);
    const Eigen::Vector3d k = unit_vector(params.star_ra_apparent.to_rad(),
                                          params.star_dec_apparent.to_rad());
    const auto star_dir =
        math::Direction<core::GCRF>::from_xyz(k.x(), k.y(), k.z());
    if (const auto sp = coordinates::shadow_point(params.xi_ca, params.eta_ca,
                                                  star_dir, tt, ut1)) {
        params.center_lat = sp->lat.angle();
        params.center_lon = sp->lon;
    }
    const auto k_itrf = coordinates::gcrf_to_itrf(tt, ut1) * star_dir;
    params.substar_lat = Angle::from_rad(clamped_asin(k_itrf.z()));
    params.substar_lon = Angle::from_rad(std::atan2(k_itrf.y(), k_itrf.x()));
}

/// Altitude of the Sun at the shadow centre (geodetic: the local zenith is
/// the ellipsoid normal), daylight flag and sub-solar point.
void set_sun(OccultationParameters& params, const Eigen::Vector3d& n_sun) {
    const time::EpochUTC t_utc = time::to_utc(params.t_ca);
    const auto c =
        coordinates::gcrf_to_itrf(time::to_tt(t_utc), time::to_ut1(t_utc));
    const Eigen::Vector3d sun_itrf = c.matrix() * n_sun;
    const double la = params.center_lat.to_rad();
    const double lo = params.center_lon.to_rad();
    const Eigen::Vector3d zenith(std::cos(la) * std::cos(lo),
                                 std::cos(la) * std::sin(lo), std::sin(la));
    params.sun_altitude = Angle::from_rad(clamped_asin(zenith.dot(sun_itrf)));
    params.is_daylight =
        params.sun_altitude.to_deg() > constants::SUN_ALTITUDE_LIMIT_DEG;
    params.subsolar_lat = Angle::from_rad(clamped_asin(sun_itrf.z()));
    params.subsolar_lon =
        Angle::from_rad(std::atan2(sun_itrf.y(), sun_itrf.x()));
}

/// Moon altitude over the body's direction, distance from the star and
/// phase (from the elongation).
void set_moon(OccultationParameters& params, const EventDirections& event,
              const Eigen::Vector3d& n_sun,
              const ephemeris::PlanetaryEphemeris& ephem) {
    const auto moon = ephem.getState(CelestialBody::MOON, params.t_ca);
    const auto earth = ephem.getState(CelestialBody::EARTH, params.t_ca);
    const Eigen::Vector3d n_moon =
        (moon.position.to_eigen_si() - earth.position.to_eigen_si())
            .normalized();
    const auto& place = event.asteroid.place;
    params.moon_altitude = Angle::from_rad(clamped_asin(
        unit_vector(place.ra.to_rad(), place.dec.to_rad()).dot(n_moon)));
    const Eigen::Vector3d k_star =
        unit_vector(event.star.ra.to_rad(), event.star.dec.to_rad());
    params.moon_dist = Angle::from_rad(clamped_acos(k_star.dot(n_moon)));
    const double cos_psi = std::clamp(n_sun.dot(n_moon), -1.0, 1.0);
    params.moon_phase = (1.0 - cos_psi) / 2.0;
}

/// The ephemeris is HELIOCENTRIC: getState(SUN) is (0,0,0), whose normalised
/// value is (0,0,0) too, which once made the Sun's altitude exactly 0 deg and
/// rejected every event as daylight. The Sun as seen from the Earth is minus
/// the Earth's heliocentric position.
void set_sky_conditions(OccultationParameters& params,
                        const EventDirections& event,
                        const ephemeris::PlanetaryEphemeris& ephem) {
    const auto earth = ephem.getState(CelestialBody::EARTH, params.t_ca);
    const Eigen::Vector3d n_sun = (-earth.position.to_eigen_si()).normalized();
    set_sun(params, n_sun);
    set_moon(params, event, n_sun, ephem);
}

void set_rates(OccultationParameters& params,
               const AsteroidSighting& asteroid) {
    params.total_apparent_rate =
        std::sqrt(asteroid.dra_dt.to_arcsec() * asteroid.dra_dt.to_arcsec() +
                  asteroid.ddec_dt.to_arcsec() * asteroid.ddec_dt.to_arcsec());
    // Kept for the occelmnt export, which reports them separately.
    params.geocentric_distance = asteroid.distance;
    params.d_ra_arcsec_hr = asteroid.dra_dt.to_arcsec();
    params.d_dec_arcsec_hr = asteroid.ddec_dt.to_arcsec();
}

}  // namespace

OccultationParameters event_parameters(
    const EventDirections& event, const time::EpochTDB& t_ca,
    const ephemeris::PlanetaryEphemeris* ephem) {
    OccultationParameters params = fundamental_plane_geometry(
        event.star, event.asteroid.place, event.asteroid.distance);
    params.t_ca = t_ca;
    set_shadow_velocity(params, event.star.dec, event.asteroid);
    set_rates(params, event.asteroid);
    if (ephem == nullptr) return params;
    set_heliocentric_geometry(params, event.asteroid, *ephem);
    set_apparent_star(params, event.star, *ephem);
    // Order matters: the shadow centre is where the Sun's altitude is
    // evaluated, so it comes first.
    set_shadow_centre(params);
    set_sky_conditions(params, event, *ephem);
    return params;
}

}  // namespace astdyn::astrometry::occultation
