#include "AsteroidTwoBodyPosition.hpp"

#include <cmath>

#include "AsteroidPerturbationConstants.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"

namespace astdyn::ephemeris {
namespace {

using namespace asteroid_perturbations;
using coordinates::ReferenceFrame;

/// Where the body is along its ellipse.
struct OrbitPlacement {
    double radius_au;
    double true_anomaly_rad;
};

double eccentric_anomaly(double mean_anomaly_rad, double e) {
    double E = mean_anomaly_rad;
    for (int iter = 0; iter < KEPLER_MAX_ITERATIONS; ++iter) {
        double dE =
            (E - e * std::sin(E) - mean_anomaly_rad) / (1.0 - e * std::cos(E));
        E -= dE;
        if (std::abs(dE) < KEPLER_TOLERANCE_RAD) break;
    }
    return E;
}

OrbitPlacement place_on_orbit(double a_au, double e, double mean_anomaly_rad) {
    const double E = eccentric_anomaly(mean_anomaly_rad, e);
    const double nu = 2.0 * std::atan2(std::sqrt(1.0 + e) * std::sin(E / 2.0),
                                       std::sqrt(1.0 - e) * std::cos(E / 2.0));
    return {a_au * (1.0 - e * std::cos(E)), nu};
}

/// Orbital plane -> ecliptic J2000, then -> equatorial J2000 [AU].
Eigen::Vector3d equatorial_position_au(const AsteroidData& asteroid,
                                       const OrbitPlacement& placement) {
    const double x_orb =
        placement.radius_au * std::cos(placement.true_anomaly_rad);
    const double y_orb =
        placement.radius_au * std::sin(placement.true_anomaly_rad);
    const double cos_omega = std::cos(asteroid.omega.to_rad());
    const double sin_omega = std::sin(asteroid.omega.to_rad());
    const double cos_Omega = std::cos(asteroid.Omega.to_rad());
    const double sin_Omega = std::sin(asteroid.Omega.to_rad());
    const double cos_i = std::cos(asteroid.i.to_rad());
    const double sin_i = std::sin(asteroid.i.to_rad());
    Eigen::Vector3d pos_ecliptic;
    pos_ecliptic[0] =
        (cos_Omega * cos_omega - sin_Omega * sin_omega * cos_i) * x_orb +
        (-cos_Omega * sin_omega - sin_Omega * cos_omega * cos_i) * y_orb;
    pos_ecliptic[1] =
        (sin_Omega * cos_omega + cos_Omega * sin_omega * cos_i) * x_orb +
        (-sin_Omega * sin_omega + cos_Omega * cos_omega * cos_i) * y_orb;
    pos_ecliptic[2] = (sin_omega * sin_i) * x_orb + (cos_omega * sin_i) * y_orb;
    const Eigen::Matrix3d R = ReferenceFrame::ecliptic_to_j2000();
    return R * pos_ecliptic;
}

}  // namespace

math::Vector3<core::ECLIPJ2000, physics::Distance> two_body_position(
    const AsteroidData& asteroid, time::EpochTDB t) {
    const astrometry::Angle M = asteroid.meanAnomalyAt(t);
    const Eigen::Vector3d pos_eq = equatorial_position_au(
        asteroid, place_on_orbit(asteroid.a.to_au(), asteroid.e, M.to_rad()));
    // The equatorial detour is kept: rotating back is not an exact identity
    // and the positions must stay bit for bit those of v3.1.1.
    const Eigen::Matrix3d R = ReferenceFrame::j2000_to_ecliptic();
    const Eigen::Vector3d pos_ecl = R * pos_eq;
    return math::Vector3<core::ECLIPJ2000, physics::Distance>::from_si(
        physics::Distance::from_au(pos_ecl.x()).to_m(),
        physics::Distance::from_au(pos_ecl.y()).to_m(),
        physics::Distance::from_au(pos_ecl.z()).to_m());
}

}  // namespace astdyn::ephemeris
