/**
 * @file OrbitalElements.cpp
 * @brief Element methods, Kepler's equation and the equinoctial and
 *        cometary conversions.
 */

#include "astdyn/propagation/OrbitalElements.hpp"

#include <cmath>
#include <stdexcept>

#include "OrbitalElementsConstants.hpp"
#include "WrappedAngle.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/units.hpp"
#include "astdyn/math/anomaly_conversions.hpp"
#include "astdyn/math/kepler_solver.hpp"

namespace astdyn::propagation {

using namespace elements_constants;

double KeplerianElements::period() const {
    if (!is_elliptic())
        throw std::domain_error("Period undefined for non-elliptic orbit");
    return constants::TWO_PI *
           std::sqrt(semi_major_axis * semi_major_axis * semi_major_axis /
                     gravitational_parameter);
}

double KeplerianElements::mean_motion() const {
    if (!is_elliptic())
        throw std::domain_error("Mean motion undefined for non-elliptic orbit");
    return std::sqrt(gravitational_parameter /
                     (semi_major_axis * semi_major_axis * semi_major_axis));
}

double KeplerianElements::perihelion_distance() const {
    return semi_major_axis * (1.0 - eccentricity);
}

double KeplerianElements::aphelion_distance() const {
    if (!is_elliptic())
        throw std::domain_error("Aphelion undefined for non-elliptic orbit");
    return semi_major_axis * (1.0 + eccentricity);
}

double CartesianElements::energy() const {
    double v = velocity.norm().to_au_d();
    double r = position.norm().to_au();
    double mu = gravitational_parameter * M3_S2_TO_AU3_D2;
    return v * v / 2.0 - mu / r;
}

Eigen::Vector3d CartesianElements::angular_momentum() const {
    Eigen::Vector3d r_au = position.to_eigen_si() / AU_M;
    Eigen::Vector3d v_aud =
        velocity.to_eigen_si() * (constants::SECONDS_PER_DAY / AU_M);
    return r_au.cross(v_aud);
}

double CometaryElements::semi_major_axis() const {
    if (is_parabolic())
        throw std::domain_error("Semi-major axis infinite for parabolic orbit");
    return perihelion_distance / (1.0 - eccentricity);
}

double solve_kepler_equation(double M, double e, double tolerance,
                             int max_iter) {
    using astdyn::core::Radian;
    using astdyn::math::KeplerSolverOptions;

    const auto options = KeplerSolverOptions{e, tolerance, max_iter};
    const auto result = astdyn::math::solve_kepler_elliptic(Radian(M), options);
    if (!result.has_value())
        throw std::runtime_error(
            "Kepler equation failed to converge (AstDyn Kernel)");
    return result->value;
}

double eccentric_to_true_anomaly(double E, double e) {
    using astdyn::core::Radian;
    return astdyn::math::eccentric_to_true_anomaly(Radian(E), e).value;
}

double true_to_eccentric_anomaly(double nu, double e) {
    using astdyn::core::Radian;
    return astdyn::math::true_to_eccentric_anomaly(Radian(nu), e).value;
}

namespace {

// tan(i/2) as sin(i)/(1+cos(i)), safe for i < π. At i = π the prograde
// equinoctial set is singular by design: the value is clamped.
double tan_half_inclination(double i) {
    double cos_i = std::cos(i);
    if (std::abs(1.0 + cos_i) < RETROGRADE_TOLERANCE)
        return RETROGRADE_TAN_HALF_I;
    return std::sin(i) / (1.0 + cos_i);
}

}  // namespace

EquinoctialElements keplerian_to_equinoctial(const KeplerianElements& kep) {
    EquinoctialElements eq;
    eq.epoch = kep.epoch;
    eq.gravitational_parameter = kep.gravitational_parameter;
    double e = kep.eccentricity;
    double Omega = kep.longitude_ascending_node;
    double omega = kep.argument_perihelion;
    eq.a = kep.semi_major_axis;
    eq.h = e * std::sin(omega + Omega);
    eq.k = e * std::cos(omega + Omega);
    double tan_half_i = tan_half_inclination(kep.inclination);
    eq.p = tan_half_i * std::sin(Omega);
    eq.q = tan_half_i * std::cos(Omega);
    eq.lambda = kep.mean_anomaly + omega + Omega;
    return eq;
}

KeplerianElements equinoctial_to_keplerian(const EquinoctialElements& eq) {
    KeplerianElements kep;
    kep.epoch = eq.epoch;
    kep.gravitational_parameter = eq.gravitational_parameter;
    kep.semi_major_axis = eq.a;
    kep.eccentricity = std::sqrt(eq.h * eq.h + eq.k * eq.k);
    kep.inclination = 2.0 * std::atan(std::sqrt(eq.p * eq.p + eq.q * eq.q));
    double Omega = std::atan2(eq.p, eq.q);
    double omega_plus_Omega = std::atan2(eq.h, eq.k);
    kep.argument_perihelion = wrapped_two_pi(omega_plus_Omega - Omega);
    kep.mean_anomaly = wrapped_two_pi(eq.lambda - omega_plus_Omega);
    kep.longitude_ascending_node = wrapped_two_pi(Omega);
    return kep;
}

CometaryElements keplerian_to_cometary(const KeplerianElements& kep) {
    CometaryElements com;
    com.epoch = kep.epoch;
    com.gravitational_parameter = kep.gravitational_parameter;
    com.perihelion_distance = kep.perihelion_distance();
    com.eccentricity = kep.eccentricity;
    com.inclination = kep.inclination;
    com.longitude_ascending_node = kep.longitude_ascending_node;
    com.argument_perihelion = kep.argument_perihelion;
    double time_since_perihelion = -kep.mean_anomaly / kep.mean_motion();
    com.time_perihelion =
        time::EpochTDB::from_mjd(kep.epoch.mjd() + time_since_perihelion);
    return com;
}

KeplerianElements cometary_to_keplerian(const CometaryElements& com) {
    KeplerianElements kep;
    kep.epoch = com.epoch;
    kep.gravitational_parameter = com.gravitational_parameter;
    kep.semi_major_axis = com.semi_major_axis();
    kep.eccentricity = com.eccentricity;
    kep.inclination = com.inclination;
    kep.longitude_ascending_node = com.longitude_ascending_node;
    kep.argument_perihelion = com.argument_perihelion;
    const double a = kep.semi_major_axis;
    double n = std::sqrt(com.gravitational_parameter / (a * a * a));
    kep.mean_anomaly = n * (com.epoch.mjd() - com.time_perihelion.mjd());
    return kep;
}

}  // namespace astdyn::propagation
