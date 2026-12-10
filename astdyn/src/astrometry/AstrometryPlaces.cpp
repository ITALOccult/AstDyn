#include "AstrometryPlaces.hpp"

#include <cmath>
#include <iostream>

#include "AstrometryConstants.hpp"
#include "astdyn/astrometry/AstrometricCorrector.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/ephemeris/DE441Provider.hpp"

namespace astdyn::astrometry::places {

namespace {

using namespace reduction;

/// Angle in [0, 2 pi) as degrees, with the constants of the verbose
/// output.
double verbose_degrees(double angle_rad) {
    if (angle_rad < 0) angle_rad += 2.0 * VERBOSE_PI;
    return angle_rad * DEGREES_PER_HALF_TURN / VERBOSE_PI;
}

}  // namespace

ObserverPlace observer_place(ephemeris::DE441Provider& de441,
                             const time::EpochTDB& t_obs,
                             const Eigen::Vector3d& observatory_gcrf) {
    return {de441.getState(ephemeris::CelestialBody::EARTH, t_obs)
                .position.to_eigen_si(),
            de441.getState(ephemeris::CelestialBody::SUN, t_obs)
                .position.to_eigen_si(),
            observatory_gcrf};
}

Eigen::Vector3d observer_helio_ecl_m(const ObserverPlace& place) {
    Eigen::Vector3d observer_bary = place.earth_bary + place.observatory_gcrf;
    const auto& sun = place.sun_bary;
    return coordinates::ReferenceFrame::transform_pos<core::GCRF,
                                                      core::ECLIPJ2000>(
               math::Vector3<core::GCRF, physics::Distance>::from_si(
                   observer_bary.x() - sun.x(), observer_bary.y() - sun.y(),
                   observer_bary.z() - sun.z()))
        .to_eigen_si();
}

void print_observer(const ObserverPlace& place,
                    const Eigen::Vector3d& observer_helio_ecl) {
    std::cout << "[Astrometry] Observer Helio Ecl Position Norm: "
              << observer_helio_ecl.norm() / VERBOSE_METERS_PER_AU << " AU\n";
    std::cout << "[Astrometry] Observer Bary Position: "
              << (place.earth_bary + place.observatory_gcrf).transpose() /
                     VERBOSE_METERS_PER_AU
              << " AU\n";
}

Eigen::Vector3d topocentric_rho_ecl(const Eigen::Vector3d& asteroid_helio_ecl,
                                    const Eigen::Vector3d& observer_helio_ecl) {
    const auto& a = asteroid_helio_ecl;
    const auto& o = observer_helio_ecl;
    return Eigen::Vector3d(a.x() - o.x(), a.y() - o.y(), a.z() - o.z());
}

Eigen::Vector3d equatorial_of(const Eigen::Vector3d& rho_ecl) {
    return coordinates::ReferenceFrame::transform_pos<core::ECLIPJ2000,
                                                      core::GCRF>(
               math::Vector3<core::ECLIPJ2000, physics::Distance>::from_si(
                   rho_ecl.x(), rho_ecl.y(), rho_ecl.z()))
        .to_eigen_si();
}

void print_direction(const Eigen::Vector3d& rho_ecl,
                     const Eigen::Vector3d& rho_eq) {
    std::cout << "[Astrometry] Ecliptic Lon: "
              << verbose_degrees(std::atan2(rho_ecl.y(), rho_ecl.x()))
              << " deg\n";
    std::cout << "[Astrometry] Equatorial RA (Geometric): "
              << verbose_degrees(std::atan2(rho_eq(1), rho_eq(0))) << " deg\n";
}

Eigen::Vector3d topocentric_corrected(const Eigen::Vector3d& rho_eq,
                                      const ObserverPlace& place,
                                      const Eigen::Vector3d& earth_velocity,
                                      const AstDynConfig& cfg) {
    Eigen::Vector3d q_sun =
        place.sun_bary - (place.earth_bary + place.observatory_gcrf);
    AstrometricSettings a_settings;
    a_settings.aberrazione_differenziale = cfg.aberrazione_differenziale;
    a_settings.deflessione_relativistica = cfg.deflessione_relativistica;
    return AstrometricCorrector(a_settings)
        .apply(rho_eq, earth_velocity, q_sun);
}

Eigen::Vector3d geocentric_corrected(const Eigen::Vector3d& rho_eq,
                                     ephemeris::DE441Provider& de441,
                                     const time::EpochTDB& t_obs,
                                     const AstrometricSettings& settings) {
    Eigen::Vector3d q_sun =
        de441.getPosition(ephemeris::CelestialBody::SUN, t_obs).to_eigen_si() -
        de441.getPosition(ephemeris::CelestialBody::EARTH, t_obs).to_eigen_si();
    Eigen::Vector3d v_earth =
        de441.getVelocity(ephemeris::CelestialBody::EARTH, t_obs).to_eigen_si();
    return AstrometricCorrector(settings).apply(rho_eq, v_earth, q_sun);
}

}  // namespace astdyn::astrometry::places
