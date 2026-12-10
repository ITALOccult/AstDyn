/**
 * @file SABA4Kepler.cpp
 * @brief Keplerian drift of SABA4Integrator.
 *
 * The eccentric-anomaly increment dE solves, by Newton,
 * n dt = dE - (1 - r0/a) sin dE + sigma0/sqrt(a) (1 - cos dE).
 */
#include "SABA4Kepler.hpp"

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/propagation/SABA4Coefficients.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace astdyn::propagation::saba4 {

using astdyn::constants::GMS;

namespace {

/// Elements of the osculating orbit needed by the f and g functions.
struct KeplerOrbit {
    double r0;
    double inv_a;
    double a;
    double n;
    double ec;  ///< e cos E0
    double es;  ///< e sin E0
};

/// Orbit, step and eccentric-anomaly increment of one drift.
struct KeplerArc {
    KeplerOrbit orbit;
    double dt;
    double dE;
};

double bound_inverse_semi_major_axis(double r0, const Eigen::VectorXd& p) {
    const double inv_a = 2.0 / r0 - p.squaredNorm() / GMS;
    if (inv_a <= 0.0) {
        throw std::runtime_error(
            "SABA4Integrator: Keplerian drift needs a bound orbit (energy >= "
            "0)");
    }
    return inv_a;
}

KeplerOrbit orbit_of(const Eigen::VectorXd& q, const Eigen::VectorXd& p) {
    const double r0 = q.norm();
    const double inv_a = bound_inverse_semi_major_axis(r0, p);
    const double a = 1.0 / inv_a;
    const double sigma0 = q.dot(p) / std::sqrt(GMS);
    return {r0,
            inv_a,
            a,
            std::sqrt(GMS * inv_a * inv_a * inv_a),
            1.0 - r0 * inv_a,
            sigma0 / std::sqrt(a)};
}

double newton_correction(const KeplerOrbit& o, double dE, double mean) {
    const double s = std::sin(dE), c = std::cos(dE);
    const double g = dE - o.ec * s + o.es * (1.0 - c) - mean;
    return g / (1.0 - o.ec * c + o.es * s);
}

double eccentric_anomaly_step(const KeplerOrbit& o, double mean) {
    double dE = mean;
    for (int iter = 0; iter < KEPLER_MAX_ITERATIONS; ++iter) {
        const double step = newton_correction(o, dE, mean);
        dE -= step;
        if (std::abs(step) < KEPLER_TOLERANCE * std::max(1.0, std::abs(dE)))
            break;
    }
    return dE;
}

Eigen::Vector3d drifted_position(const Eigen::VectorXd& q,
                                 const Eigen::VectorXd& p,
                                 const KeplerArc& arc) {
    const double s = std::sin(arc.dE), c = std::cos(arc.dE);
    const double fg_f = 1.0 - arc.orbit.a / arc.orbit.r0 * (1.0 - c);
    const double fg_g = arc.dt + (s - arc.dE) / arc.orbit.n;
    return fg_f * q + fg_g * p;
}

Eigen::VectorXd drifted_velocity(const Eigen::VectorXd& q,
                                 const Eigen::VectorXd& p,
                                 const Eigen::Vector3d& q_new,
                                 const KeplerArc& arc) {
    const double r = q_new.norm();
    const double fdot = -std::sqrt(GMS * arc.orbit.a) * std::sin(arc.dE) /
                        (r * arc.orbit.r0);
    const double gdot = 1.0 - arc.orbit.a / r * (1.0 - std::cos(arc.dE));
    return fdot * q + gdot * p;
}

}  // namespace

Phase phase_of(const Eigen::VectorXd& y, double t) {
    if (y.size() != STATE_SIZE) {
        throw std::invalid_argument(
            "SABA4Integrator: only the 6-component state of one body is "
            "supported "
            "(got " +
            std::to_string(y.size()) + " components)");
    }
    return {y.head<SPACE_DIMENSIONS>(), y.tail<SPACE_DIMENSIONS>(), t};
}

Eigen::VectorXd state_of(const Phase& phase) {
    Eigen::VectorXd y(STATE_SIZE);
    y << phase.q, phase.p;
    return y;
}

void kepler_drift(Eigen::VectorXd& q, Eigen::VectorXd& p, double dt) {
    const KeplerOrbit orbit = orbit_of(q, p);
    const KeplerArc arc{orbit, dt, eccentric_anomaly_step(orbit, orbit.n * dt)};
    const Eigen::Vector3d q_new = drifted_position(q, p, arc);
    p = drifted_velocity(q, p, q_new, arc);
    q = q_new;
}

}  // namespace astdyn::propagation::saba4
