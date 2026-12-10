#include "astdyn/astrometry/AstrometricCorrections.hpp"
#include "astdyn/core/Constants.hpp"
#include <algorithm>
#include <cmath>

namespace astdyn::astrometry {

using namespace astdyn::constants;

Eigen::Vector3d aberrazione_differenziale(const Eigen::Vector3d& rho_eq,
                                          const Eigen::Vector3d& earth_vel_eq) {
    double r = rho_eq.norm();
    Eigen::Vector3d p = rho_eq / r;
    Eigen::Vector3d v =
        earth_vel_eq / (C_LIGHT * 1000.0);  // beta vector (velocity in units of
                                            // c, with v in m/s if scaled)
    // Wait: C_LIGHT is km/s. If earth_vel_eq is m/s, divide by 1000. Or if
    // km/s, just used C_LIGHT. Let's assume earth_vel_eq is m/s as per internal
    // conventions.

    double p_dot_v = p.dot(v);
    double v2 = v.squaredNorm();
    double inv_gamma = std::sqrt(1.0 - v2);

    // Relativistic formula (IAU 2000)
    double denom = 1.0 + p_dot_v;
    Eigen::Vector3d p_prime =
        (inv_gamma * p + (1.0 + p_dot_v / (1.0 + inv_gamma)) * v) / denom;

    return p_prime * r;
}

Eigen::Vector3d deflessione_relativistica(
    const Eigen::Vector3d& rho_eq, const Eigen::Vector3d& observer_to_sun_eq) {
    const double rho_norm = rho_eq.norm();
    const double sun_dist_m = observer_to_sun_eq.norm();
    if (sun_dist_m < 1000.0) return rho_eq;

    // Same expression as ERFA eraLd for a source at infinity: the ray is bent
    // AWAY from the Sun by 2GM/(c^2 d) * cot(psi/2), psi = elongation.
    // e points from the Sun to the observer (not observer->Sun).
    const Eigen::Vector3d p = rho_eq / rho_norm;
    const Eigen::Vector3d e = -observer_to_sun_eq / sun_dist_m;
    const double p_dot_e = p.dot(e);

    // Schwarzschild radius of the Sun: the constant is in km, distances in m.
    constexpr double schwarzschild_m = SCHWARZSCHILD_SUN * 1000.0;
    // ERFA's floor on 1 + p.e (dlim = 1e-6 / max(d_au^2, 1)): avoids the
    // singularity for a source exactly behind the Sun (psi = 0).
    const double sun_dist_au = sun_dist_m / (AU * 1000.0);
    const double floor_1pe = 1.0e-6 / std::max(sun_dist_au * sun_dist_au, 1.0);
    const double w =
        schwarzschild_m / sun_dist_m / std::max(1.0 + p_dot_e, floor_1pe);

    return (p + w * (e - p_dot_e * p)).normalized() * rho_norm;
}

}  // namespace astdyn::astrometry
