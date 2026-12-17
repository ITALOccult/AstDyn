/**
 * @file CloseApproach.cpp
 * @brief Implementation of close approach detection
 * @author ITALOccult AstDyn Team
 * @date 2025-11-24
 */

#include "astdyn/close_approach/CloseApproach.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>

#include "CloseApproachSearch.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"

namespace astdyn::close_approach {

using namespace astdyn::propagation;
using namespace astdyn::ephemeris;
using namespace search;

namespace {

/// Bracket [a, b] of a one-dimensional search [MJD].
struct Interval {
    double a;
    double b;
};

/// Golden-section minimum of f inside the bracket: midpoint of the last
/// bracket.
double golden_section_minimum(const std::function<double(double)>& f,
                              Interval bracket, double tol, int max_iter) {
    const double PHI = GOLDEN_RATIO;
    double a = bracket.a, b = bracket.b;
    double x1 = b - (b - a) / PHI, x2 = a + (b - a) / PHI;
    double f1 = f(x1), f2 = f(x2);
    for (int i = 0; i < max_iter && std::abs(b - a) > tol; ++i) {
        if (f1 < f2) {
            b = x2;
            x2 = x1;
            f2 = f1;
            x1 = b - (b - a) / PHI;
            f1 = f(x1);
        } else {
            a = x1;
            x1 = x2;
            f1 = f2;
            x2 = a + (b - a) / PHI;
            f2 = f(x2);
        }
    }
    return (a + b) / 2.0;
}

std::vector<BodyType> bodies_to_scan(const CloseApproachSettings& settings) {
    if (settings.bodies_to_check.empty())
        return {ALL_PLANETS.begin(), ALL_PLANETS.end()};
    return settings.bodies_to_check;
}

void sort_by_time(std::vector<CloseApproach>& approaches) {
    std::sort(approaches.begin(), approaches.end(),
              [](const auto& a, const auto& b) {
                  return a.time.mjd() < b.time.mjd();
              });
}

std::shared_ptr<PlanetaryEphemeris> ephemeris_or_default(
    const std::shared_ptr<PlanetaryEphemeris>& ephemeris) {
    return ephemeris ? ephemeris : std::make_shared<PlanetaryEphemeris>();
}

void require_forward_window(time::EpochTDB t_start, time::EpochTDB t_end) {
    if (t_end.mjd() <= t_start.mjd())
        throw std::invalid_argument("t_end must be > t_start");
}

BPlaneCoordinates zero_b_plane() {
    BPlaneCoordinates b_plane;
    b_plane.xi = 0.0;
    b_plane.zeta = 0.0;
    b_plane.b_magnitude = 0.0;
    b_plane.theta = 0.0;
    return b_plane;
}

// Basis according to Opik/Kizner theory: x normal to the velocity and Z
// (X when the velocity is close to Z), y = k x x.
std::pair<Eigen::Vector3d, Eigen::Vector3d> b_plane_axes(
    const Eigen::Vector3d& k_hat) {
    Eigen::Vector3d x_hat = k_hat.cross(Eigen::Vector3d::UnitZ());
    if (x_hat.norm() < MIN_AXIS_CROSS_NORM)
        x_hat = k_hat.cross(Eigen::Vector3d::UnitX());
    x_hat.normalize();
    return {x_hat, k_hat.cross(x_hat)};
}

}  // namespace

CloseApproachDetector::CloseApproachDetector(
    std::shared_ptr<Propagator> propagator,
    std::shared_ptr<PlanetaryEphemeris> ephemeris,
    const CloseApproachSettings& settings)
    : propagator_(propagator), ephemeris_(ephemeris), settings_(settings) {
    if (!propagator_) {
        throw std::invalid_argument("CloseApproachDetector: null propagator");
    }
}

CloseApproachDetector::BodyDistances CloseApproachDetector::distances_at(
    time::EpochTDB t, const GcrfState& state,
    const std::vector<BodyType>& bodies) const {
    BodyDistances distances;
    for (auto b : bodies) distances[b] = {compute_distance(t, state, b), true};
    return distances;
}

// Daily steps; the approaches are sorted by time at the end.
std::vector<CloseApproach> CloseApproachDetector::detect(
    const GcrfState& initial_state, time::EpochTDB t_start,
    time::EpochTDB t_end) {
    require_forward_window(t_start, t_end);
    std::vector<CloseApproach> approaches;
    const std::vector<BodyType> bodies = bodies_to_scan(settings_);
    double t = t_start.mjd();
    GcrfState prev_state = initial_state;
    BodyDistances prev_distances = distances_at(t_start, prev_state, bodies);
    while (t < t_end.mjd()) {
        double t_next_val = std::min(t + SEARCH_STEP_DAYS, t_end.mjd());
        time::EpochTDB t_next = time::EpochTDB::from_mjd(t_next_val);
        auto current_state =
            propagator_->propagate_cartesian(prev_state, t_next);
        const ScanStep step{std::max(t - SEARCH_STEP_DAYS, t_start.mjd()), t,
                            t_next, prev_state, current_state};
        for (auto b : bodies)
            check_body_approaches(b, step, prev_distances, approaches);
        t = t_next_val;
        prev_state = current_state;
    }
    sort_by_time(approaches);
    return approaches;
}

// A local minimum: the distance, decreasing until the previous step, grows
// again while inside the detection distance. Up to 4.2.1 the decreasing
// part was not required, so every day after a minimum was recorded again.
void CloseApproachDetector::check_body_approaches(
    BodyType body, const ScanStep& step, BodyDistances& prev_distances,
    std::vector<CloseApproach>& approaches) {
    if (!settings_.should_check_body(body)) return;
    const double d_curr =
        compute_distance(step.t_next, step.current_state, body);
    const BodyTrend previous = prev_distances[body];
    const bool is_growing = d_curr > previous.distance_m;
    if (is_growing && previous.is_approaching &&
        previous.distance_m < settings_.detection_distance) {
        if (auto ca = approach_in(step, body)) approaches.push_back(*ca);
    }
    prev_distances[body] = {d_curr, !is_growing};
}

std::optional<CloseApproach> CloseApproachDetector::approach_in(
    const ScanStep& step, BodyType body) const {
    time::EpochTDB t_ca =
        settings_.refine_time ? detect_approach_time(step, body) : step.t_next;
    auto state_ca = propagator_->propagate_cartesian(step.prev_state, t_ca);
    auto ca = build_approach(t_ca, state_ca, body);
    if (ca.distance < settings_.detection_distance) return ca;
    return std::nullopt;
}

std::vector<CloseApproach> CloseApproachDetector::detect(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial_orbit,
    time::EpochTDB t_start, time::EpochTDB t_end) {
    auto cart_ecl =
        propagation::keplerian_to_cartesian<core::ECLIPJ2000>(initial_orbit);
    auto pos_gcrf = coordinates::ReferenceFrame::transform_pos<core::ECLIPJ2000,
                                                               core::GCRF>(
        cart_ecl.position, cart_ecl.epoch);
    auto vel_gcrf = coordinates::ReferenceFrame::transform_vel<core::ECLIPJ2000,
                                                               core::GCRF>(
        cart_ecl.position, cart_ecl.velocity, cart_ecl.epoch);
    GcrfState cart_gcrf(cart_ecl.epoch, pos_gcrf, vel_gcrf, cart_ecl.gm);
    return detect(cart_gcrf, t_start, t_end);
}

double CloseApproachDetector::compute_distance(time::EpochTDB t,
                                               const GcrfState& state,
                                               BodyType body) const {
    auto planet_pos = ephemeris_or_default(ephemeris_)
                          ->getPosition(celestial_body_of(body), t);
    return (state.position.to_eigen_si() - planet_pos.to_eigen_si()).norm();
}

// The propagator carries the state from the start of the step.
time::EpochTDB CloseApproachDetector::detect_approach_time(
    const ScanStep& step, BodyType body) const {
    auto f = [&](double mjd) {
        auto t = time::EpochTDB::from_mjd(mjd);
        return compute_distance(
            t, propagator_->propagate_cartesian(step.prev_state, t), body);
    };
    return time::EpochTDB::from_mjd(golden_section_minimum(
        f, {step.t_bracket_mjd, step.t_next.mjd()}, settings_.time_tolerance,
        settings_.max_refinement_iter));
}

CloseApproach CloseApproachDetector::build_approach(time::EpochTDB t,
                                                    const GcrfState& state,
                                                    BodyType body) const {
    CloseApproach ca;
    ca.time = t;
    ca.body = body;
    ca.position_object = state.position;
    ca.velocity_object = state.velocity;
    const auto ephemeris = ephemeris_or_default(ephemeris_);
    const CelestialBody cb = celestial_body_of(body);
    ca.position_body = ephemeris->getPosition(cb, t);
    ca.velocity_body = ephemeris->getVelocity(cb, t);
    ca.rel_position = ca.position_object - ca.position_body;
    ca.rel_velocity = ca.velocity_object - ca.velocity_body;
    ca.distance = ca.rel_position.norm().to_m();
    ca.relative_velocity_mag = ca.rel_velocity.norm().to_ms();
    if (settings_.compute_b_plane && ca.distance > settings_.min_distance)
        ca.b_plane = compute_b_plane(ca);
    return ca;
}

// b points from the focus to the closest point, projected on the axes.
BPlaneCoordinates CloseApproachDetector::compute_b_plane(
    const CloseApproach& ca) const {
    Eigen::Vector3d v_rel = ca.rel_velocity.to_eigen_si();
    Eigen::Vector3d r_rel = ca.rel_position.to_eigen_si();
    double v_norm = v_rel.norm();
    if (v_norm < MIN_RELATIVE_SPEED) return zero_b_plane();
    Eigen::Vector3d k_hat = v_rel / v_norm;
    if (r_rel.cross(v_rel).norm() < MIN_ANGULAR_MOMENTUM) return zero_b_plane();
    const auto [x_hat, y_hat] = b_plane_axes(k_hat);
    BPlaneCoordinates b_plane;
    b_plane.xi = r_rel.dot(x_hat);
    b_plane.zeta = r_rel.dot(y_hat);
    b_plane.b_magnitude =
        std::sqrt(b_plane.xi * b_plane.xi + b_plane.zeta * b_plane.zeta);
    b_plane.theta = std::atan2(b_plane.zeta, b_plane.xi);
    return b_plane;
}

}  // namespace astdyn::close_approach
