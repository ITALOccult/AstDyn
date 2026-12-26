/**
 * @file LambertSolver.cpp
 * @brief Universal variables implementation for Lambert's problem.
 */

#include "astdyn/math/LambertSolver.hpp"
#include "astdyn/math/LambertConstants.hpp"
#include <cmath>

namespace astdyn::math {

using namespace lambert;
using VelocityVector = math::Vector3<core::GCRF, physics::Velocity>;
using PositionVector = math::Vector3<core::GCRF, physics::Distance>;

/// Boundary values of one transfer.
struct LambertSolver::Transfer {
    const PositionVector& r1;
    const PositionVector& r2;
    time::TimeDuration dt;
    physics::GravitationalParameter mu;
    bool is_retrograde;
};

/// Canonical (AU, day) quantities of the transfer.
struct LambertIteration::Geometry {
    double r1_au, r2_au;
    double A;
    double mu_au;
    double dt_days;
};

/// Current psi and its bisection bracket.
struct LambertIteration::PsiBracket {
    double psi, up, low;
};

double LambertIteration::C(double z) {
    if (z > STUMPFF_SERIES_THRESHOLD)
        return (1.0 - std::cos(std::sqrt(z))) / z;
    if (z < -STUMPFF_SERIES_THRESHOLD)
        return (std::cosh(std::sqrt(-z)) - 1.0) / (-z);
    return STUMPFF_C0 - z / STUMPFF_C1 + z * z / STUMPFF_C2;
}

double LambertIteration::S(double z) {
    if (z > STUMPFF_SERIES_THRESHOLD) {
        const double sz = std::sqrt(z);
        return (sz - std::sin(sz)) / (sz * sz * sz);
    }
    if (z < -STUMPFF_SERIES_THRESHOLD) {
        const double sz = std::sqrt(-z);
        return (std::sinh(sz) - sz) / (sz * sz * sz);
    }
    return STUMPFF_S0 - z / STUMPFF_S1 + z * z / STUMPFF_S2;
}

double LambertIteration::y_of(const Geometry& g, double psi) {
    return g.r1_au + g.r2_au +
           g.A * (psi * S(psi) - 1.0) / std::sqrt(C(psi));
}

double LambertIteration::flight_time_days(const Geometry& g, double psi,
                                          double y) {
    const double chi = std::sqrt(y / C(psi));
    return (chi * chi * chi * S(psi) + g.A * std::sqrt(y)) /
           std::sqrt(g.mu_au);
}

LambertSolver::PsiBracket LambertIteration::raise_lower_bound(const Geometry& g,
                                                              PsiBracket b) {
    double y = y_of(g, b.psi);
    while (y < 0.0) {
        b.low += PSI_LOWER_STEP;
        b.psi = b.low;
        y = y_of(g, b.psi);
    }
    return b;
}

double LambertIteration::universal_psi(const Geometry& g) {
    PsiBracket b{0.0, PSI_BOUND_FACTOR * constants::PI * constants::PI,
                 -PSI_BOUND_FACTOR * constants::PI};
    for (int iter = 0; iter < MAX_ITERATIONS; ++iter) {
        if (g.A > 0.0 && y_of(g, b.psi) < 0.0) b = raise_lower_bound(g, b);
        const double t = flight_time_days(g, b.psi, y_of(g, b.psi));
        if (std::abs(t - g.dt_days) < TIME_TOLERANCE_DAY) break;
        if (t < g.dt_days) b.low = b.psi;
        if (!(t < g.dt_days)) b.up = b.psi;
        b.psi = (b.up + b.low) / 2.0;
    }
    return b.psi;
}

VelocityVector LambertSolver::solve(const PositionVector& r1_vec,
                                    const PositionVector& r2_vec,
                                    time::TimeDuration dt,
                                    physics::GravitationalParameter mu) {
    return solve_transfer({r1_vec, r2_vec, dt, mu, false});
}

VelocityVector LambertSolver::solve_retrograde(
    const PositionVector& r1_vec, const PositionVector& r2_vec,
    time::TimeDuration dt, physics::GravitationalParameter mu) {
    return solve_transfer({r1_vec, r2_vec, dt, mu, true});
}

LambertSolver::Geometry LambertSolver::geometry_of(
    const Transfer& tr, const Eigen::Vector3d& r1_au,
    const Eigen::Vector3d& r2_au) {
    Geometry g{tr.r1.norm().to_au(), tr.r2.norm().to_au(), 0.0,
               tr.mu.to_au3_d2(), tr.dt.to_days()};
    double cos_theta = r1_au.dot(r2_au) / (g.r1_au * g.r2_au);
    if (tr.is_retrograde && r1_au.cross(r2_au).z() >= 0) cos_theta = -cos_theta;
    g.A = std::sqrt(g.r1_au * g.r2_au * (1.0 + cos_theta));
    return g;
}

Eigen::Vector3d LambertIteration::start_velocity_au_d(
    const Geometry& g, const Eigen::Vector3d& r1_au,
    const Eigen::Vector3d& r2_au) {
    const double y = y_of(g, universal_psi(g));
    const double f = 1.0 - y / g.r1_au;
    return (r2_au - f * r1_au) / (g.A * std::sqrt(y / g.mu_au));
}

VelocityVector LambertSolver::solve_transfer(const Transfer& tr) {
    const double au_m = constants::AU * constants::METERS_PER_KM;
    const Eigen::Vector3d r1v = tr.r1.to_eigen_si() * (1.0 / au_m);
    const Eigen::Vector3d r2v = tr.r2.to_eigen_si() * (1.0 / au_m);
    const Geometry g = geometry_of(tr, r1v, r2v);
    if (g.A == 0.0) return VelocityVector();
    const Eigen::Vector3d v1_aupd = start_velocity_au_d(g, r1v, r2v);
    const double v_scale = au_m / constants::SECONDS_PER_DAY;
    return VelocityVector::from_si(v1_aupd.x() * v_scale,
                                   v1_aupd.y() * v_scale,
                                   v1_aupd.z() * v_scale);
}

}  // namespace astdyn::math
