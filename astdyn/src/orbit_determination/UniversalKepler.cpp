#include "UniversalKepler.hpp"

#include <algorithm>
#include <cmath>

#include "GoodingIODConstants.hpp"

namespace astdyn::orbit_determination::gooding_iod {

namespace {

/// Invariants of the orbit for the universal-variable equations.
struct UniversalOrbit {
    double r0_mag;
    double sigma0;
    double alpha;  ///< 1/a
    double mu;
};

UniversalOrbit universal_orbit(const KeplerStart& start, double mu) {
    const auto& r0 = start.position_au;
    const auto& v0 = start.velocity_au_d;
    double r0_mag = r0.norm();
    double sigma0 = r0.dot(v0) / std::sqrt(mu);
    double alpha = 2.0 / r0_mag - v0.squaredNorm() / mu;
    return {r0_mag, sigma0, alpha, mu};
}

double hyperbolic_first_guess(const KeplerStart& start,
                              const UniversalOrbit& orbit, double dt_days) {
    const double mu = orbit.mu;
    double a = 1.0 / orbit.alpha;
    double denom = start.position_au.dot(start.velocity_au_d) +
                   std::copysign(std::sqrt(-mu * a), dt_days) *
                       (1.0 - orbit.r0_mag * orbit.alpha);
    return std::copysign(1.0, dt_days) * std::sqrt(-a) *
           std::log(std::max(MIN_LOG_ARGUMENT,
                             -2.0 * mu * orbit.alpha * dt_days / denom));
}

double first_guess(const KeplerStart& start, const UniversalOrbit& orbit,
                   double dt_days) {
    if (orbit.alpha > PARABOLIC_ALPHA_LIMIT)
        return std::sqrt(orbit.mu) * dt_days * orbit.alpha;
    if (orbit.alpha < -PARABOLIC_ALPHA_LIMIT)
        return hyperbolic_first_guess(start, orbit, dt_days);
    return std::sqrt(orbit.mu) * dt_days / orbit.r0_mag;
}

double radius_at(const UniversalOrbit& orbit, double chi) {
    double psi = chi * chi * orbit.alpha;
    double c = stumpff_c(psi), s = stumpff_s(psi);
    return orbit.sigma0 * chi * (1.0 - psi * s) +
           (1.0 - orbit.r0_mag * orbit.alpha) * chi * chi * c + orbit.r0_mag;
}

double time_at(const UniversalOrbit& orbit, double chi) {
    double psi = chi * chi * orbit.alpha;
    double c = stumpff_c(psi), s = stumpff_s(psi);
    return (orbit.sigma0 * chi * chi * c +
            (1.0 - orbit.r0_mag * orbit.alpha) * chi * chi * chi * s +
            orbit.r0_mag * chi) /
           std::sqrt(orbit.mu);
}

double universal_anomaly(const KeplerStart& start, const UniversalOrbit& orbit,
                         double dt_days) {
    double chi = first_guess(start, orbit, dt_days);
    for (int iter = 0; iter < KEPLER_MAX_ITERATIONS; ++iter) {
        double r_mag = radius_at(orbit, chi);
        double t_pred = time_at(orbit, chi);
        double dchi = (dt_days - t_pred) * std::sqrt(orbit.mu) / r_mag;
        chi += dchi;
        if (std::abs(dchi) < KEPLER_TOLERANCE) break;
    }
    return chi;
}

}  // namespace

double stumpff_c(double z) {
    if (z > STUMPFF_SERIES_LIMIT) return (1.0 - std::cos(std::sqrt(z))) / z;
    if (z < -STUMPFF_SERIES_LIMIT)
        return (std::cosh(std::sqrt(-z)) - 1.0) / (-z);
    return STUMPFF_C0 - z / STUMPFF_C1_DIVISOR + z * z / STUMPFF_C2_DIVISOR;
}

double stumpff_s(double z) {
    if (z > STUMPFF_SERIES_LIMIT) {
        double sz = std::sqrt(z);
        return (sz - std::sin(sz)) / (sz * sz * sz);
    }
    if (z < -STUMPFF_SERIES_LIMIT) {
        double sz = std::sqrt(-z);
        return (std::sinh(sz) - sz) / (sz * sz * sz);
    }
    return STUMPFF_S0 - z / STUMPFF_S1_DIVISOR + z * z / STUMPFF_S2_DIVISOR;
}

std::optional<Eigen::Vector3d> kepler_position(const KeplerStart& start,
                                               double dt_days, double mu) {
    const UniversalOrbit orbit = universal_orbit(start, mu);
    const double chi = universal_anomaly(start, orbit, dt_days);
    double psi = chi * chi * orbit.alpha;
    double c = stumpff_c(psi), s = stumpff_s(psi);
    if (radius_at(orbit, chi) < MIN_RADIUS_AU) return std::nullopt;
    double f = 1.0 - chi * chi * c / orbit.r0_mag;
    double g = dt_days - chi * chi * chi * s / std::sqrt(mu);
    return Eigen::Vector3d(f * start.position_au + g * start.velocity_au_d);
}

}  // namespace astdyn::orbit_determination::gooding_iod
