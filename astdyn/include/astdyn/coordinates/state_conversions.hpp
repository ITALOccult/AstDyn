#ifndef ASTDYN_COORDINATES_STATE_CONVERSIONS_HPP
#define ASTDYN_COORDINATES_STATE_CONVERSIONS_HPP

#include <limits>
#include "astdyn/types/orbital_state.hpp"
#include "astdyn/math/kepler_solver.hpp"
#include "astdyn/math/anomaly_conversions.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/math/frame_algebra.hpp"
#include "rotation_matrices.hpp"

namespace astdyn::coordinates {

using core::Radian;
using types::AuDayTag;
using types::CartesianTag;
using types::KeplerianTag;
using types::OrbitalState;
namespace constants = astdyn::constants;

/// Eccentric anomaly of @p state, or NaN when there is no elliptic solution.
/// The safeguarded solver always converges for 0 <= e < 1; for e >= 1 the
/// result is NaN rather than a silent E = M.
template <typename Frame>
[[nodiscard]] constexpr double eccentric_anomaly_or_nan(
    const OrbitalState<Frame, KeplerianTag>& state) {
    const auto E_opt = math::solve_kepler_elliptic(
        Radian(state.m_anomaly()), math::KeplerSolverOptions{state.e()});
    return E_opt.has_value() ? E_opt->value
                             : std::numeric_limits<double>::quiet_NaN();
}

/// Position and velocity in the perifocal (orbital plane) frame.
template <typename Frame>
struct PerifocalState {
    math::Vector3<Frame, core::Meter> position;
    math::Vector3<Frame, core::Meter> velocity;
};

/// Perifocal state for semi-major axis @p a, eccentricity @p e and
/// eccentric anomaly @p E.
template <typename Frame>
[[nodiscard]] constexpr PerifocalState<Frame> perifocal_state(double a,
                                                              double e,
                                                              double E,
                                                              double mu) {
    const double nu = math::eccentric_to_true_anomaly(Radian(E), e).value;
    const double r = a * (1.0 - e * std::cos(E)), v_f = std::sqrt(mu * a) / r;
    const double cos_n = std::cos(nu), sin_n = std::sin(nu);
    using Vector = math::Vector3<Frame, core::Meter>;
    return {Vector::from_si(r * cos_n, r * sin_n, 0.0),
            Vector::from_si(-v_f * std::sin(E),
                            v_f * std::sqrt(1.0 - e * e) * std::cos(E), 0.0)};
}

/**
 * @brief Converts Keplerian elements to Cartesian state.
 * @tparam Frame Any reference frame.
 */
template <typename Frame>
[[nodiscard]] constexpr OrbitalState<Frame, CartesianTag, AuDayTag>
keplerian_to_cartesian(const OrbitalState<Frame, KeplerianTag>& state,
                       const double mu = constants::GM_EARTH) {
    const PerifocalState<Frame> perifocal = perifocal_state<Frame>(
        state.a(), state.e(), eccentric_anomaly_or_nan(state), mu);

    // Rotation: Perifocal -> Local Frame
    const auto rot = rotation_z(Radian(-state.raan()))
                         .multiply(rotation_x(Radian(-state.i())))
                         .multiply(rotation_z(Radian(-state.arg_peri())));

    const auto final_pos = rot.multiply(perifocal.position);
    const auto final_vel = rot.multiply(perifocal.velocity);

    return OrbitalState<Frame, CartesianTag, AuDayTag>(
        {final_pos.x_si(), final_pos.y_si(), final_pos.z_si(), final_vel.x_si(),
         final_vel.y_si(), final_vel.z_si()});
}

}  // namespace astdyn::coordinates

#endif  // ASTDYN_COORDINATES_STATE_CONVERSIONS_HPP
