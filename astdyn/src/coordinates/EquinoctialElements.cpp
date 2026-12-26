/**
 * @file EquinoctialElements.cpp
 * @brief Conversions of the equinoctial elements.
 */

#include "astdyn/coordinates/EquinoctialElements.hpp"

#include <algorithm>
#include <array>

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/core/MemberPointer.hpp"

namespace astdyn {
namespace coordinates {

namespace {

using EquinoctialField = MemberPointer<EquinoctialElementValues, double>;

/// Elements in the order of the Jacobian columns (a, h, k, p, q, λ).
constexpr std::array<EquinoctialField, STATE_SIZE> EQUINOCTIAL_FIELDS = {
    &EquinoctialElementValues::a, &EquinoctialElementValues::h,
    &EquinoctialElementValues::k, &EquinoctialElementValues::p,
    &EquinoctialElementValues::q, &EquinoctialElementValues::lambda};

std::array<double, STATE_SIZE> equinoctial_steps(double a) {
    using namespace equinoctial;
    return {std::max(std::abs(a) * RELATIVE_SEMI_MAJOR_AXIS_STEP,
                     MIN_SEMI_MAJOR_AXIS_STEP_KM),
            NONSINGULAR_ELEMENT_STEP,
            NONSINGULAR_ELEMENT_STEP,
            NONSINGULAR_ELEMENT_STEP,
            NONSINGULAR_ELEMENT_STEP,
            MEAN_LONGITUDE_STEP_RAD};
}

CartesianState shifted_cartesian(const EquinoctialElementValues& values,
                                 int element, double step) {
    EquinoctialElementValues shifted = values;
    shifted.*EQUINOCTIAL_FIELDS[element] += step;
    return EquinoctialElements(shifted).to_cartesian();
}

Vector6d central_difference(const CartesianState& plus,
                            const CartesianState& minus, double step) {
    Vector6d column;
    for (int i = 0; i < SPACE_DIMENSIONS; ++i) {
        column(i) = (plus.position()(i) - minus.position()(i)) / (2.0 * step);
        column(i + SPACE_DIMENSIONS) =
            (plus.velocity()(i) - minus.velocity()(i)) / (2.0 * step);
    }
    return column;
}

}  // namespace

KeplerianElements EquinoctialConversions::to_keplerian() const {
    return KeplerianElements(KeplerianElementValues{
        values_.a, eccentricity(), inclination(),
        KeplerAnomaly::normalized_angle(RAAN()),
        KeplerAnomaly::normalized_angle(argument_of_periapsis()),
        KeplerAnomaly::normalized_angle(mean_anomaly()), values_.mu});
}

EquinoctialElements EquinoctialElements::from_keplerian(
    const KeplerianElements& kep) {
    const KeplerianElementValues& k = kep.values();
    double lon_peri = k.omega + k.Omega;  // ω + Ω
    double tan_half_i = std::tan(k.i / 2.0);
    return EquinoctialElements(EquinoctialElementValues{
        k.a, k.e * std::sin(lon_peri), k.e * std::cos(lon_peri),
        tan_half_i * std::sin(k.Omega), tan_half_i * std::cos(k.Omega),
        k.M + lon_peri, k.mu});
}

// Central differences in the equinoctial elements stay well defined for
// e = 0 and i = 0, where the Keplerian Jacobian is singular.
Matrix6d EquinoctialConversions::jacobian_to_cartesian() const {
    Matrix6d J = Matrix6d::Zero();
    const std::array<double, STATE_SIZE> steps = equinoctial_steps(values_.a);
    for (int j = 0; j < STATE_SIZE; ++j) {
        const double s = steps[j];
        J.col(j) = central_difference(shifted_cartesian(values_, j, s),
                                      shifted_cartesian(values_, j, -s), s);
    }
    return J;
}

}  // namespace coordinates
}  // namespace astdyn
