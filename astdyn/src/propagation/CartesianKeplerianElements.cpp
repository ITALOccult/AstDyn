/**
 * @file CartesianKeplerianElements.cpp
 * @brief Keplerian <-> Cartesian element conversions.
 *
 * CartesianElements are always SI (m, m/s, m³/s²); KeplerianElements are in
 * AU and AU³/day².
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "OrbitalElementsConstants.hpp"
#include "astdyn/coordinates/state_conversions.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/propagation/OrbitalElements.hpp"
#include "astdyn/types/orbital_state.hpp"

namespace astdyn::propagation {

namespace {

using namespace elements_constants;

/// Vectors of a Cartesian state that fix the shape and orientation [SI].
struct SiOrbitVectors {
    Eigen::Vector3d r;
    Eigen::Vector3d v;
    Eigen::Vector3d h;
    Eigen::Vector3d e_vec;
    double r_mag;
    double v_mag;
    double e;
};

/// Node vector n = ẑ × h and its norm.
struct NodeVector {
    Eigen::Vector3d n;
    double n_mag;
};

CartesianElements finalize_cartesian(
    const KeplerianElements& kep, const std::array<double, STATE_SIZE>& raw) {
    CartesianElements cart;
    cart.epoch = kep.epoch;
    cart.gravitational_parameter =
        kep.gravitational_parameter * AU3_D2_TO_M3_S2;
    cart.position = math::Vector3<core::GCRF, physics::Distance>::from_si(
        raw[0] * AU_M, raw[1] * AU_M, raw[2] * AU_M);
    cart.velocity = math::Vector3<core::GCRF, physics::Velocity>::from_si(
        raw[SPACE_DIMENSIONS] * AU_PER_DAY_M_S,
        raw[SPACE_DIMENSIONS + 1] * AU_PER_DAY_M_S,
        raw[SPACE_DIMENSIONS + 2] * AU_PER_DAY_M_S);
    return cart;
}

SiOrbitVectors si_orbit_vectors(const CartesianElements& cart, double mu) {
    SiOrbitVectors o;
    o.r = Eigen::Vector3d(cart.position.x_si(), cart.position.y_si(),
                          cart.position.z_si());
    o.v = Eigen::Vector3d(cart.velocity.x_si(), cart.velocity.y_si(),
                          cart.velocity.z_si());
    o.r_mag = o.r.norm();
    o.v_mag = o.v.norm();
    o.h = o.r.cross(o.v);
    double rdot = o.r.dot(o.v);
    o.e_vec = ((o.v_mag * o.v_mag - mu / o.r_mag) * o.r - rdot * o.v) / mu;
    o.e = o.e_vec.norm();
    return o;
}

/// a = -μ/(2ε) with ε = v²/2 - μ/r; infinite for a parabola [AU].
double semi_major_axis_au(const SiOrbitVectors& o, double mu) {
    double specific_energy = o.v_mag * o.v_mag / 2.0 - mu / o.r_mag;
    double a = std::numeric_limits<double>::infinity();
    if (!(std::abs(specific_energy) < DEGENERATE_TOLERANCE))
        a = -mu / (2.0 * specific_energy);
    return a / AU_M;
}

/// Angle in [0, 2π] from its cosine; the second half when side < 0.
double angle_from_cosine(double cosine, double side) {
    double angle = std::acos(std::clamp(cosine, -1.0, 1.0));
    if (side < 0.0) angle = constants::TWO_PI - angle;
    return angle;
}

NodeVector node_vector_of(const Eigen::Vector3d& h) {
    Eigen::Vector3d k(0, 0, 1);
    Eigen::Vector3d n = k.cross(h);
    return {n, n.norm()};
}

double ascending_node_of(const NodeVector& node) {
    if (!(node.n_mag > DEGENERATE_TOLERANCE)) return 0.0;
    return angle_from_cosine(node.n(0) / node.n_mag, node.n(1));
}

double perihelion_argument_of(const NodeVector& node, const SiOrbitVectors& o) {
    if (!(node.n_mag > DEGENERATE_TOLERANCE && o.e > DEGENERATE_TOLERANCE))
        return 0.0;
    return angle_from_cosine(node.n.dot(o.e_vec) / (node.n_mag * o.e),
                             o.e_vec(2));
}

double mean_anomaly_of(const SiOrbitVectors& o) {
    double nu = 0.0;
    if (o.e > DEGENERATE_TOLERANCE)
        nu =
            angle_from_cosine(o.e_vec.dot(o.r) / (o.e * o.r_mag), o.r.dot(o.v));
    double E = true_to_eccentric_anomaly(nu, o.e);
    return E - o.e * std::sin(E);
}

}  // namespace

CartesianElements keplerian_to_cartesian(const KeplerianElements& kep) {
    using namespace astdyn::types;
    const auto state_kep = OrbitalState<core::GCRF, KeplerianTag>(
        {kep.semi_major_axis, kep.eccentricity, kep.inclination,
         kep.longitude_ascending_node, kep.argument_perihelion,
         kep.mean_anomaly});
    const auto state_cart = astdyn::coordinates::keplerian_to_cartesian(
        state_kep, kep.gravitational_parameter);
    return finalize_cartesian(kep, state_cart.raw_values());
}

KeplerianElements cartesian_to_keplerian(const CartesianElements& cart) {
    KeplerianElements kep;
    kep.epoch = cart.epoch;
    kep.gravitational_parameter =
        cart.gravitational_parameter * M3_S2_TO_AU3_D2;
    const double mu = cart.gravitational_parameter;
    const SiOrbitVectors o = si_orbit_vectors(cart, mu);
    kep.semi_major_axis = semi_major_axis_au(o, mu);
    kep.eccentricity = o.e;
    kep.inclination = std::acos(std::clamp(o.h(2) / o.h.norm(), -1.0, 1.0));
    const NodeVector node = node_vector_of(o.h);
    kep.longitude_ascending_node = ascending_node_of(node);
    kep.argument_perihelion = perihelion_argument_of(node, o);
    kep.mean_anomaly = mean_anomaly_of(o);
    return kep;
}

}  // namespace astdyn::propagation
