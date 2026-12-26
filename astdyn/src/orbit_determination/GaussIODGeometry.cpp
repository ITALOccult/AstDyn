#include "GaussIODGeometry.hpp"

#include <algorithm>
#include <cmath>

#include "GaussIODConstants.hpp"
#include "astdyn/core/Constants.hpp"

namespace astdyn::orbit_determination::gauss_iod {

namespace {

/// d0 = l1 . (l2 x l3) and d(i, j) = r_i . cross_j, with cross = l2 x l3,
/// l1 x l3, l1 x l2.
struct GaussDeterminants {
    double d0;
    Eigen::Matrix3d d;
};

GaussDeterminants determinants_of(const GaussGeometry& g) {
    const auto& l = g.los;
    const std::array<Eigen::Vector3d, IOD_OBSERVATIONS> cross{
        l[1].cross(l[2]), l[0].cross(l[2]), l[0].cross(l[1])};
    GaussDeterminants det{l[0].dot(l[1].cross(l[2])), Eigen::Matrix3d()};
    for (int i = 0; i < IOD_OBSERVATIONS; ++i) {
        for (int j = 0; j < IOD_OBSERVATIONS; ++j)
            det.d(i, j) = g.observer_au[i].dot(cross[j]);
    }
    return det;
}

/// c1 = g3/det, c3 = -g1/det; nullopt when they are ill-conditioned.
std::optional<std::pair<double, double>> lagrange_coefficients(
    double u, const GaussGeometry& g) {
    const auto [f1, g1] = fg_series(u, g.tau1_days);
    const auto [f3, g3] = fg_series(u, g.tau3_days);
    const double det = f1 * g3 - f3 * g1;
    if (std::abs(det) <
        std::max(MIN_DETERMINANT, RELATIVE_DETERMINANT_THRESHOLD *
                                      (std::abs(f1 * g3) + std::abs(f3 * g1))))
        return std::nullopt;
    if (std::abs(g3 / det) > MAX_LAGRANGE_COEFFICIENT ||
        std::abs(-g1 / det) > MAX_LAGRANGE_COEFFICIENT)
        return std::nullopt;
    return std::pair{g3 / det, -g1 / det};
}

Eigen::Vector3d ranges_from(double c1, double c3,
                            const GaussDeterminants& det) {
    const auto& D = det.d;
    return {(D(1, 0) - c1 * D(0, 0) - c3 * D(2, 0)) / (c1 * det.d0),
            -(c1 * D(0, 1) - D(1, 1) + c3 * D(2, 1)) / det.d0,
            (D(1, 2) - c1 * D(0, 2) - c3 * D(2, 2)) / (c3 * det.d0)};
}

/// New slant ranges [AU] from the current middle one.
std::optional<Eigen::Vector3d> gauss_step(double rho2_au,
                                          const GaussGeometry& g,
                                          const GaussDeterminants& det,
                                          const GaussIODSettings& settings) {
    auto r2_vec = g.observer_au[1] + rho2_au * g.los[1];
    double r2_mag = r2_vec.norm();
    if (r2_mag < MIN_HELIOCENTRIC_DISTANCE_AU) return std::nullopt;
    const auto c = lagrange_coefficients(
        settings.mu.to_au3_d2() / (r2_mag * r2_mag * r2_mag), g);
    if (!c) return std::nullopt;
    return ranges_from(c->first, c->second, det);
}

std::optional<SlantRanges> converged_ranges(const Eigen::Vector3d& rho_au,
                                            int iterations) {
    if (rho_au[0] < 0 || rho_au[1] < 0 || rho_au[2] < 0) return std::nullopt;
    return SlantRanges{{physics::Distance::from_au(rho_au[0]),
                        physics::Distance::from_au(rho_au[1]),
                        physics::Distance::from_au(rho_au[2])},
                       iterations};
}

/// Displacement per second [m] at the middle position, from the f and g
/// series at @p u.
static auto middle_velocity(
    const std::array<ObserverPosition, IOD_OBSERVATIONS>& radius,
    const GaussGeometry& geometry, double u) {
    const auto first = fg_series(u, geometry.tau1_days);
    const auto last = fg_series(u, geometry.tau3_days);
    const double det_days =
        first.first * last.second - last.first * first.second;
    return (radius[2] * first.first - radius[0] * last.first) / det_days /
           constants::SECONDS_PER_DAY;
}

}  // namespace

std::pair<double, double> fg_series(double u, double tau_days) {
    double f = 1.0 - u * tau_days * tau_days / 2.0;
    double g = tau_days - ONE_SIXTH * u * tau_days * tau_days * tau_days;
    return {f, g};
}

std::optional<SlantRanges> solve_slant_ranges(
    const GaussGeometry& geometry, const GaussIODSettings& settings) {
    const GaussDeterminants det = determinants_of(geometry);
    if (std::abs(det.d0) < MIN_TRIPLE_PRODUCT) return std::nullopt;
    double rho2_au = INITIAL_RHO2_AU;
    for (int iterations = 0; iterations < settings.max_iterations;
         ++iterations) {
        const auto rho = gauss_step(rho2_au, geometry, det, settings);
        if (!rho) return std::nullopt;
        double delta = std::abs((*rho)[1] - rho2_au);
        rho2_au = (*rho)[1];
        if (delta < settings.tolerance.to_au())
            return converged_ranges(*rho, iterations);
    }
    return std::nullopt;
}

// v2 = (f1 r3 - f3 r1) / (g1 f3 - g3 f1), from the series at the middle
// distance [m/s].
physics::CartesianStateTyped<core::GCRF> middle_state(
    const std::array<ObserverPosition, IOD_OBSERVATIONS>& radius,
    const GaussGeometry& geometry, const GaussIODSettings& settings,
    time::EpochTDB t2_tdb) {
    double r2_mag_au = radius[1].norm().to_au();
    double u = settings.mu.to_au3_d2() / (r2_mag_au * r2_mag_au * r2_mag_au);
    const auto v2_vec = middle_velocity(radius, geometry, u);
    return physics::CartesianStateTyped<core::GCRF>::from_si(
        t2_tdb,
        {radius[1].x_si(), radius[1].y_si(), radius[1].z_si(), v2_vec.x_si(),
         v2_vec.y_si(), v2_vec.z_si()},
        physics::GravitationalParameter::from_si(
            physics::GravitationalParameter::sun().to_m3_s2()));
}

}  // namespace astdyn::orbit_determination::gauss_iod
