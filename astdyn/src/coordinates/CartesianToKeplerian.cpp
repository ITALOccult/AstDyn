/**
 * @file CartesianToKeplerian.cpp
 * @brief Keplerian elements of a Cartesian state.
 *
 * Reference: Vallado, "Fundamentals of Astrodynamics and Applications".
 */

#include "CartesianToKeplerian.hpp"

#include <algorithm>
#include <limits>

namespace astdyn::coordinates {

namespace {

using keplerian::DEGENERATE_VECTOR;

/// Vectors of a Cartesian state that fix the orientation of the orbit.
struct OrbitVectors {
    Vector3d r;
    Vector3d v;
    Vector3d n;
    Vector3d e_vec;
    double r_mag;
    double n_mag;
    double e;
};

OrbitVectors orbit_vectors(const CartesianState& state) {
    OrbitVectors o;
    o.r = state.position();
    o.v = state.velocity();
    double mu = state.mu();
    o.r_mag = o.r.norm();
    double v_mag = o.v.norm();
    Vector3d k(0, 0, 1);
    o.n = k.cross(o.r.cross(o.v));
    o.n_mag = o.n.norm();
    o.e_vec = ((v_mag * v_mag - mu / o.r_mag) * o.r - o.r.dot(o.v) * o.v) / mu;
    o.e = o.e_vec.norm();
    return o;
}

double semi_major_axis_of(const OrbitVectors& o, double mu) {
    double v_mag = o.v.norm();
    double energy = v_mag * v_mag / 2.0 - mu / o.r_mag;
    if (std::abs(energy) < keplerian::PARABOLIC_ENERGY)
        return std::numeric_limits<double>::infinity();
    return -mu / (2.0 * energy);
}

double inclination_of(const OrbitVectors& o) {
    Vector3d h = o.r.cross(o.v);
    return std::acos(std::clamp(h.z() / h.norm(), -1.0, 1.0));
}

/// Angle in [0, 2π] from its cosine; the second half when side < 0.
double angle_from_cosine(double cosine, double side) {
    double angle = std::acos(std::clamp(cosine, -1.0, 1.0));
    if (side < 0.0) angle = 2.0 * constants::PI - angle;
    return angle;
}

double ascending_node_of(const OrbitVectors& o) {
    if (!(o.n_mag > DEGENERATE_VECTOR)) return 0.0;  // equatorial orbit
    return angle_from_cosine(o.n.x() / o.n_mag, o.n.y());
}

double periapsis_argument_of(const OrbitVectors& o) {
    const bool is_eccentric = o.e > DEGENERATE_VECTOR;
    if (o.n_mag > DEGENERATE_VECTOR && is_eccentric)
        return angle_from_cosine(o.n.dot(o.e_vec) / (o.n_mag * o.e),
                                 o.e_vec.z());
    if (is_eccentric) return std::atan2(o.e_vec.y(), o.e_vec.x());
    return 0.0;  // circular orbit
}

/// True anomaly; argument of latitude (or true longitude) when circular.
double true_anomaly_of(const OrbitVectors& o) {
    if (o.e > DEGENERATE_VECTOR)
        return angle_from_cosine(o.e_vec.dot(o.r) / (o.e * o.r_mag),
                                 o.r.dot(o.v));
    if (o.n_mag > DEGENERATE_VECTOR)
        return angle_from_cosine(o.n.dot(o.r) / (o.n_mag * o.r_mag), o.r.z());
    return std::atan2(o.r.y(), o.r.x());
}

double normalized_angle(double angle) {
    angle = std::fmod(angle, 2.0 * constants::PI);
    if (angle < 0.0) angle += 2.0 * constants::PI;
    return angle;
}

}  // namespace

KeplerianElementValues keplerian_values_of(const CartesianState& state) {
    const OrbitVectors o = orbit_vectors(state);
    const double mu = state.mu();
    const double nu = true_anomaly_of(o);
    return KeplerianElementValues{
        semi_major_axis_of(o, mu),
        o.e,
        inclination_of(o),
        normalized_angle(ascending_node_of(o)),
        normalized_angle(periapsis_argument_of(o)),
        normalized_angle(KeplerAnomaly::true_to_mean_anomaly(nu, o.e)),
        mu};
}

}  // namespace astdyn::coordinates
