#include "astdyn/propagation/RelativeMultiBodyPropagator.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/propagation/MultiBodyConstants.hpp"
#include "astdyn/propagation/StateVectorAu.hpp"

namespace astdyn::propagation {

namespace {

constexpr double kSecondsPerDaySquared =
    constants::SECONDS_PER_DAY * constants::SECONDS_PER_DAY;

/// gm * separation / |separation|^3, zero for coincident bodies.
Eigen::Vector3d inverse_square_pull(double gm,
                                    const Eigen::Vector3d& separation_au) {
    const double dist = separation_au.norm();
    if (dist > MIN_BODY_SEPARATION_AU)
        return gm * separation_au / (dist * dist * dist);
    return Eigen::Vector3d::Zero();
}

/// Primary absolute; satellites relative to the primary [AU, AU/day].
Eigen::VectorXd relative_state_vector(
    const std::vector<MultiBodyState>& states) {
    const MultiBodyState& primary = states[0];
    Eigen::VectorXd y0(states.size() * STATE_SIZE);
    y0.segment<STATE_SIZE>(0) =
        state_vector_au(primary.position, primary.velocity);
    for (size_t i = 1; i < states.size(); ++i)
        y0.segment<STATE_SIZE>(i * STATE_SIZE) =
            state_vector_au(states[i].position - primary.position,
                            states[i].velocity - primary.velocity);
    return y0;
}

/// Satellite @p initial with the absolute state: primary plus @p y.
MultiBodyState satellite_state(const MultiBodyState& initial,
                               const MultiBodyState& primary,
                               const StateVectorAu& y) {
    MultiBodyState s = initial;
    s.position = primary.position + position_from_au(y);
    s.velocity = primary.velocity + velocity_from_au(y);
    return s;
}

/// The primary, then the satellites, at the relative state vectors @p y.
static std::vector<MultiBodyState> absolute_states(
    const std::vector<MultiBodyState>& initial_states,
    const Eigen::VectorXd& y) {
    std::vector<MultiBodyState> results;
    results.reserve(initial_states.size());
    results.push_back(
        body_state_from_au(initial_states[0], y.segment<STATE_SIZE>(0)));
    for (size_t i = 1; i < initial_states.size(); ++i)
        results.push_back(
            satellite_state(initial_states[i], results[0],
                            y.segment<STATE_SIZE>(i * STATE_SIZE)));
    return results;
}

}  // namespace

RelativeMultiBodyPropagator::RelativeMultiBodyPropagator(
    std::shared_ptr<Integrator> integrator,
    std::shared_ptr<ForceField> force_field)
    : integrator_(std::move(integrator)),
      force_field_(std::move(force_field)) {}

Eigen::Vector3d RelativeDynamics::primary_acceleration(
    const time::EpochTDB& t, const Eigen::VectorXd& y) const {
    const Eigen::Vector3d external = force_field->total_acceleration(
        t, y.segment<SPACE_DIMENSIONS>(0),
        y.segment<SPACE_DIMENSIONS>(SPACE_DIMENSIONS));
    // Reflex pull of all the satellites on the primary.
    Eigen::Vector3d reflex = Eigen::Vector3d::Zero();
    for (size_t i = 1; i < n_bodies; ++i)
        reflex += inverse_square_pull(
            gms[i], y.segment<SPACE_DIMENSIONS>(i * STATE_SIZE));
    return external + reflex;
}

Eigen::Vector3d RelativeDynamics::satellite_acceleration(
    size_t i, const time::EpochTDB& t, const Eigen::VectorXd& y) const {
    const Eigen::Vector3d rho_i = y.segment<SPACE_DIMENSIONS>(i * STATE_SIZE);
    // External forces act on the absolute satellite state.
    Eigen::Vector3d accel = force_field->total_acceleration(
        t, y.segment<SPACE_DIMENSIONS>(0) + rho_i,
        y.segment<SPACE_DIMENSIONS>(SPACE_DIMENSIONS) +
            y.segment<SPACE_DIMENSIONS>(i * STATE_SIZE + SPACE_DIMENSIONS));
    accel -= inverse_square_pull(gms[0], rho_i);
    for (size_t j = 1; j < n_bodies; ++j) {
        if (i == j) continue;
        const Eigen::Vector3d rho_j =
            y.segment<SPACE_DIMENSIONS>(j * STATE_SIZE);
        accel -= inverse_square_pull(gms[j], rho_i - rho_j);
    }
    return accel;
}

Eigen::VectorXd RelativeDynamics::operator()(double t_sec,
                                             const Eigen::VectorXd& y) const {
    Eigen::VectorXd dy(n_bodies * STATE_SIZE);
    const time::EpochTDB t = time::EpochTDB::from_mjd(
        t0.mjd() + t_sec / constants::SECONDS_PER_DAY);
    const Eigen::Vector3d a0 = primary_acceleration(t, y);
    dy.segment<SPACE_DIMENSIONS>(0) =
        y.segment<SPACE_DIMENSIONS>(SPACE_DIMENSIONS) /
        constants::SECONDS_PER_DAY;
    dy.segment<SPACE_DIMENSIONS>(SPACE_DIMENSIONS) = a0 / kSecondsPerDaySquared;
    for (size_t i = 1; i < n_bodies; ++i) {
        const size_t first = i * STATE_SIZE;
        // Relative motion: satellite acceleration minus primary acceleration.
        dy.segment<SPACE_DIMENSIONS>(first) =
            y.segment<SPACE_DIMENSIONS>(first + SPACE_DIMENSIONS) /
            constants::SECONDS_PER_DAY;
        dy.segment<SPACE_DIMENSIONS>(first + SPACE_DIMENSIONS) =
            (satellite_acceleration(i, t, y) - a0) / kSecondsPerDaySquared;
    }
    return dy;
}

std::vector<MultiBodyState> RelativeMultiBodyPropagator::propagate(
    const std::vector<MultiBodyState>& initial_states,
    time::EpochTDB start_time, time::EpochTDB target_time) {
    if (initial_states.empty()) return {};
    RelativeDynamics dynamics{
        force_field_, {}, initial_states.size(), start_time};
    for (const auto& body : initial_states)
        dynamics.gms.push_back(body.gm.to_au3_d2());
    const double dt_sec =
        (target_time.mjd() - start_time.mjd()) * constants::SECONDS_PER_DAY;
    const Eigen::VectorXd yf = integrator_->integrate(
        dynamics, relative_state_vector(initial_states), 0.0, dt_sec);
    return absolute_states(initial_states, yf);
}

}  // namespace astdyn::propagation
