#include "astdyn/astrometry/AstrometricCorrectionsConstants.hpp"
#include "astdyn/astrometry/AstrometricCorrections.hpp"
#include "astdyn/core/Constants.hpp"
#include <algorithm>
#include <cmath>

namespace astdyn::astrometry {

using namespace astdyn::constants;

Eigen::Vector3d aberrazione_differenziale(const Eigen::Vector3d& rho_eq,
                                          const Eigen::Vector3d& earth_vel_eq) {
    const double r = rho_eq.norm();
    const Eigen::Vector3d p = rho_eq / r;
    // beta vector: earth_vel_eq in m/s, C_LIGHT in km/s.
    const Eigen::Vector3d v = earth_vel_eq / (C_LIGHT * METERS_PER_KM);

    const double p_dot_v = p.dot(v);
    const double inv_gamma = std::sqrt(1.0 - v.squaredNorm());

    // Relativistic formula (IAU 2000)
    return Eigen::Vector3d(
               (inv_gamma * p + (1.0 + p_dot_v / (1.0 + inv_gamma)) * v) /
               (1.0 + p_dot_v)) *
           r;
}

namespace {

/// Bending of a ray by the Sun, as eraLd: @p alignment is null for a source
/// exactly behind the Sun, and ERFA's floor on it (dlim = 1e-6 /
/// max(d_au^2, 1)) avoids the singularity there.
double solar_bending(double sun_dist_m, double alignment) {
    // Schwarzschild radius of the Sun: the constant is in km, distances in m.
    constexpr double schwarzschild_m = SCHWARZSCHILD_SUN * METERS_PER_KM;
    const double sun_dist_au = sun_dist_m / (AU * METERS_PER_KM);
    const double floor =
        ERFA_DEFLECTION_LIMIT / std::max(sun_dist_au * sun_dist_au, 1.0);
    return schwarzschild_m / sun_dist_m / std::max(alignment, floor);
}

}  // namespace

Eigen::Vector3d deflessione_relativistica(
    const Eigen::Vector3d& rho_eq, const Eigen::Vector3d& observer_to_sun_eq) {
    const double sun_dist_m = observer_to_sun_eq.norm();
    if (sun_dist_m < MIN_DEFLECTION_SUN_DISTANCE_M) return rho_eq;

    // ERFA eraLd for a source at infinity: the ray is bent AWAY from the Sun
    // by 2GM/(c^2 d) cot(psi/2); e points from the Sun to the observer.
    const Eigen::Vector3d p = rho_eq / rho_eq.norm();
    const Eigen::Vector3d e = -observer_to_sun_eq / sun_dist_m;
    const double p_dot_e = p.dot(e);
    const double w = solar_bending(sun_dist_m, 1.0 + p_dot_e);
    return (p + w * (e - p_dot_e * p)).normalized() * rho_eq.norm();
}

Eigen::Vector3d deflected_finite_source(
    const Eigen::Vector3d& observer_to_source_m,
    const Eigen::Vector3d& observer_to_sun_m) {
    const Eigen::Vector3d p = observer_to_source_m.normalized();
    const double sun_dist_m = observer_to_sun_m.norm();
    if (sun_dist_m < MIN_DEFLECTION_SUN_DISTANCE_M) return p;
    const Eigen::Vector3d e = -observer_to_sun_m / sun_dist_m;
    const Eigen::Vector3d q =
        (observer_to_source_m - observer_to_sun_m).normalized();
    const double w = solar_bending(sun_dist_m, q.dot(q + e));
    return (p + w * p.cross(e.cross(q))).normalized();
}

}  // namespace astdyn::astrometry
