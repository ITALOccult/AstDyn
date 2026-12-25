/**
 * @file KeplerianElements.cpp
 * @brief Implementation of Keplerian elements conversions
 *
 * Reference: Vallado, "Fundamentals of Astrodynamics and Applications".
 */

#include "astdyn/coordinates/KeplerianElements.hpp"

#include <algorithm>
#include <array>

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/core/MemberPointer.hpp"
#include "CartesianToKeplerian.hpp"

namespace astdyn {
namespace coordinates {

namespace {

struct PerifocalState {
    Vector3d position;
    Vector3d velocity;
};

struct ElementTrigonometry {
    double cos_O;
    double sin_O;
    double cos_i;
    double sin_i;
    double cos_o;
    double sin_o;
};

using ElementField = MemberPointer<KeplerianElementValues, double>;

/// Elements in the order of the Jacobian columns (a, e, i, Ω, ω, M).
constexpr std::array<ElementField, STATE_SIZE> ELEMENT_FIELDS = {
    &KeplerianElementValues::a,     &KeplerianElementValues::e,
    &KeplerianElementValues::i,     &KeplerianElementValues::Omega,
    &KeplerianElementValues::omega, &KeplerianElementValues::M};

PerifocalState perifocal_state(double nu, double p,
                               const KeplerianElementValues& values) {
    PerifocalState state;
    double r = p / (1.0 + values.e * std::cos(nu));
    state.position << r * std::cos(nu), r * std::sin(nu), 0.0;
    double sqrt_mu_p = std::sqrt(values.mu / p);
    state.velocity << -sqrt_mu_p * std::sin(nu),
        sqrt_mu_p * (values.e + std::cos(nu)), 0.0;
    return state;
}

ElementTrigonometry trigonometry_of(const KeplerianElementValues& values) {
    return {std::cos(values.Omega), std::sin(values.Omega),
            std::cos(values.i),     std::sin(values.i),
            std::cos(values.omega), std::sin(values.omega)};
}

/// R = R3(-Ω) * R1(-i) * R3(-ω)
Matrix3d perifocal_to_inertial(const ElementTrigonometry& t) {
    Matrix3d R;
    R(0, 0) = t.cos_O * t.cos_o - t.sin_O * t.sin_o * t.cos_i;
    R(0, 1) = -t.cos_O * t.sin_o - t.sin_O * t.cos_o * t.cos_i;
    R(0, 2) = t.sin_O * t.sin_i;

    R(1, 0) = t.sin_O * t.cos_o + t.cos_O * t.sin_o * t.cos_i;
    R(1, 1) = -t.sin_O * t.sin_o + t.cos_O * t.cos_o * t.cos_i;
    R(1, 2) = -t.cos_O * t.sin_i;

    R(2, 0) = t.sin_o * t.sin_i;
    R(2, 1) = t.cos_o * t.sin_i;
    R(2, 2) = t.cos_i;
    return R;
}

std::array<double, STATE_SIZE> element_steps(
    const KeplerianElementValues& values) {
    using namespace keplerian;
    double da = std::max(values.a * RELATIVE_STEP, MIN_SEMI_MAJOR_AXIS_STEP_KM);
    double de = std::max(values.e * RELATIVE_STEP, MIN_ECCENTRICITY_STEP);
    return {
        da, de, ANGLE_STEP_RAD, ANGLE_STEP_RAD, ANGLE_STEP_RAD, ANGLE_STEP_RAD};
}

double cartesian_step(const CartesianState& state, int component) {
    using namespace keplerian;
    double dr = std::max(state.radius() * RELATIVE_STEP, MIN_POSITION_STEP_KM);
    double dv = std::max(state.speed() * RELATIVE_STEP, MIN_VELOCITY_STEP_KM_S);
    return (component < SPACE_DIMENSIONS) ? dr : dv;
}

Vector6d state_vector(const CartesianState& state) {
    Vector6d vector;
    vector << state.position(), state.velocity();
    return vector;
}

Vector6d element_vector(const KeplerianElements& elements) {
    const KeplerianElementValues& v = elements.values();
    Vector6d vector;
    vector << v.a, v.e, v.i, v.Omega, v.omega, v.M;
    return vector;
}

CartesianState shifted_state(const CartesianState& state, int component,
                             double step) {
    Vector6d vector = state_vector(state);
    vector[component] += step;
    return CartesianState(vector.head<SPACE_DIMENSIONS>(),
                          vector.tail<SPACE_DIMENSIONS>(), state.mu());
}

/// Angles (Ω, ω, M) of the perturbed elements taken within π of nominal.
Vector6d unwrapped_angles(Vector6d perturbed, const Vector6d& nominal) {
    for (int j = ASCENDING_NODE_INDEX; j < STATE_SIZE; ++j) {
        double diff = perturbed[j] - nominal[j];
        if (diff > constants::PI) diff -= 2.0 * constants::PI;
        if (diff < -constants::PI) diff += 2.0 * constants::PI;
        perturbed[j] = nominal[j] + diff;
    }
    return perturbed;
}

}  // namespace

CartesianState KeplerianElements::to_cartesian() const {
    const PerifocalState pqw =
        perifocal_state(true_anomaly(), semi_latus_rectum(), values_);
    const Matrix3d R = perifocal_to_inertial(trigonometry_of(values_));
    Vector3d position = R * pqw.position;
    Vector3d velocity = R * pqw.velocity;
    return CartesianState(position, velocity, values_.mu);
}

KeplerianElements KeplerianElements::from_cartesian(
    const CartesianState& state) {
    return KeplerianElements(keplerian_values_of(state));
}

// Finite differences are more robust than analytical derivatives for all
// orbit regimes.
Matrix6d KeplerianElements::jacobian_to_cartesian() const {
    Matrix6d J = Matrix6d::Zero();
    const std::array<double, STATE_SIZE> steps = element_steps(values_);
    const Vector6d nominal = state_vector(to_cartesian());
    for (int i = 0; i < STATE_SIZE; ++i) {
        KeplerianElementValues perturbed = values_;
        perturbed.*ELEMENT_FIELDS[i] += steps[i];
        const Vector6d shifted =
            state_vector(KeplerianElements(perturbed).to_cartesian());
        J.col(i) = (shifted - nominal) / steps[i];
    }
    return J;
}

Matrix6d KeplerianElements::jacobian_from_cartesian(
    const CartesianState& state) {
    Matrix6d J = Matrix6d::Zero();
    const Vector6d nominal = element_vector(from_cartesian(state));
    for (int i = 0; i < STATE_SIZE; ++i) {
        const double step = cartesian_step(state, i);
        const Vector6d shifted = unwrapped_angles(
            element_vector(from_cartesian(shifted_state(state, i, step))),
            nominal);
        J.col(i) = (shifted - nominal) / step;
    }
    return J;
}

}  // namespace coordinates
}  // namespace astdyn
