/**
 * @file CometaryElements.cpp
 * @brief Anomalies and Cartesian state of the cometary elements.
 */

#include "astdyn/coordinates/CometaryElements.hpp"

#include <sstream>

namespace astdyn {
namespace coordinates {

namespace {

using namespace cometary;

/// Unit vectors P̂ (towards perihelion) and Q̂ of the perifocal frame.
struct PerifocalAxes {
    Vector3d P;
    Vector3d Q;
};

double seconds_since_perihelion(const CometaryElementValues& values, double t) {
    return (t - values.T) * constants::SECONDS_PER_DAY;  // days → seconds
}

/// W = (3/2)·Δt·√(μ/(2q³))
double barker_parameter(const CometaryElementValues& values, double dt_s) {
    const double q = values.q;
    return BARKER_FACTOR * dt_s * std::sqrt(values.mu / (2.0 * q * q * q));
}

/// D³ + 3D − 3W = 0  →  D = ∛(W+√(1+W²)) + ∛(W−√(1+W²)), ν = 2 atan(D)
double parabolic_true_anomaly(double W) {
    double Y = std::cbrt(W + std::sqrt(1.0 + W * W));
    double Z = std::cbrt(W - std::sqrt(1.0 + W * W));  // negative cube root
    return 2.0 * std::atan(Y + Z);
}

/// Newton solution of e·sinh(H) − H = M_h.
double hyperbolic_anomaly(double Mh, double e) {
    double H = (std::abs(Mh) < 1.0)
                   ? Mh / (e - 1.0)
                   : std::copysign(std::log(2.0 * std::abs(Mh) / e +
                                            HYPERBOLIC_START_OFFSET),
                                   Mh);
    for (int i = 0; i < KEPLER_MAX_ITERATIONS; ++i) {
        double f = e * std::sinh(H) - H - Mh;
        double fp = e * std::cosh(H) - 1.0;
        if (std::abs(fp) < MIN_HYPERBOLIC_DERIVATIVE) break;
        double delta = -f / fp;
        H += delta;
        if (std::abs(delta) < KEPLER_TOLERANCE) break;
    }
    return H;
}

double hyperbolic_true_anomaly(double Mh, double e) {
    double H = hyperbolic_anomaly(Mh, e);
    return 2.0 *
           std::atan(std::sqrt((e + 1.0) / (e - 1.0)) * std::tanh(H / 2.0));
}

/// Newton solution of Kepler's equation E − e·sin(E) = M.
double elliptic_true_anomaly(double M, double e) {
    double E = M;
    for (int i = 0; i < KEPLER_MAX_ITERATIONS; ++i) {
        double f = E - e * std::sin(E) - M;
        double fp = 1.0 - e * std::cos(E);
        double delta = -f / fp;
        E += delta;
        if (std::abs(delta) < KEPLER_TOLERANCE) break;
    }
    return 2.0 * std::atan2(std::sqrt(1.0 + e) * std::sin(E / 2.0),
                            std::sqrt(1.0 - e) * std::cos(E / 2.0));
}

PerifocalAxes perifocal_axes(const CometaryElementValues& values) {
    double cO = std::cos(values.Omega), sO = std::sin(values.Omega);
    double co = std::cos(values.omega), so = std::sin(values.omega);
    double ci = std::cos(values.i), si = std::sin(values.i);
    return {
        Vector3d(cO * co - sO * so * ci, sO * co + cO * so * ci, so * si),
        Vector3d(-cO * so - sO * co * ci, -sO * so + cO * co * ci, co * si)};
}

/// x·P̂ + y·Q̂
Vector3d along_axes(const PerifocalAxes& axes, double x, double y) {
    return Vector3d(axes.P.x() * x + axes.Q.x() * y,
                    axes.P.y() * x + axes.Q.y() * y,
                    axes.P.z() * x + axes.Q.z() * y);
}

/// Cartesian state of an open orbit at true anomaly ν (perifocal frame,
/// then rotated to the inertial one).
CartesianState open_orbit_state(const CometaryElementValues& values,
                                double nu) {
    const double e = values.e;
    double p = values.q * (1.0 + e);  // semi-latus rectum [km]
    double r = p / (1.0 + e * std::cos(nu));
    double sqrt_mu_p = std::sqrt(values.mu / p);
    const PerifocalAxes axes = perifocal_axes(values);
    return CartesianState(along_axes(axes, r * std::cos(nu), r * std::sin(nu)),
                          along_axes(axes, -sqrt_mu_p * std::sin(nu),
                                     sqrt_mu_p * (e + std::cos(nu))),
                          values.mu);
}

}  // namespace

double CometaryMotion::mean_anomaly_at_time(double t) const {
    double dt_s = seconds_since_perihelion(values_, t);
    double a = semi_major_axis();  // negative for hyperbolic orbits
    if (values_.e < 1.0) return std::sqrt(values_.mu / (a * a * a)) * dt_s;
    if (values_.e > 1.0) return std::sqrt(values_.mu / (-a * a * a)) * dt_s;
    // Parabolic: not a mean anomaly but Barker's parameter W.
    return barker_parameter(values_, dt_s);
}

KeplerianElements CometaryMotion::to_keplerian(double t) const {
    double M = mean_anomaly_at_time(t);
    double a = semi_major_axis();
    return KeplerianElements(KeplerianElementValues{
        a, values_.e, values_.i, values_.Omega, values_.omega, M, values_.mu});
}

CometaryElements CometaryElements::from_keplerian(const KeplerianElements& kep,
                                                  double T) {
    const KeplerianElementValues& k = kep.values();
    double q = k.a * (1.0 - k.e);
    return CometaryElements(
        CometaryElementValues{q, k.e, k.i, k.Omega, k.omega, T, k.mu});
}

double CometaryMotion::true_anomaly_at_time(double t) const {
    double dt_s = seconds_since_perihelion(values_, t);
    if (is_parabolic(BARKER_TOLERANCE))
        return parabolic_true_anomaly(barker_parameter(values_, dt_s));
    double a = semi_major_axis();  // negative for hyperbolic orbits
    if (values_.e > 1.0)
        return hyperbolic_true_anomaly(
            std::sqrt(values_.mu / (-a * a * a)) * dt_s, values_.e);
    return elliptic_true_anomaly(std::sqrt(values_.mu / (a * a * a)) * dt_s,
                                 values_.e);
}

CartesianState CometaryElements::to_cartesian(double t) const {
    if (is_elliptic()) return to_keplerian(t).to_cartesian();
    return open_orbit_state(values_, true_anomaly_at_time(t));
}

std::string CometaryElements::to_string() const {
    std::ostringstream oss;
    oss << "CometaryElements:\n"
        << "  q [AU]: " << values_.q / constants::AU << "\n"
        << "  e: " << values_.e << "\n"
        << "  i [deg]: " << values_.i * constants::RAD_TO_DEG << "\n"
        << "  Ω [deg]: " << values_.Omega * constants::RAD_TO_DEG << "\n"
        << "  ω [deg]: " << values_.omega * constants::RAD_TO_DEG << "\n"
        << "  T [JD]: " << values_.T << "\n"
        << "  Type: ";
    if (is_elliptic()) {
        oss << "Elliptic\n"
            << "  a [AU]: " << semi_major_axis() / constants::AU << "\n"
            << "  T [years]: " << period() / constants::YEAR;
    } else if (is_parabolic()) {
        oss << "Parabolic";
    } else {
        oss << "Hyperbolic\n"
            << "  a [AU]: " << semi_major_axis() / constants::AU;
    }
    return oss.str();
}

}  // namespace coordinates
}  // namespace astdyn
