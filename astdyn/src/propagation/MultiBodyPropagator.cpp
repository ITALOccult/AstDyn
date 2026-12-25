#include "astdyn/propagation/MultiBodyPropagator.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/propagation/MultiBodyConstants.hpp"
#include "astdyn/propagation/StateVectorAu.hpp"

#include <iterator>

namespace astdyn::propagation {

namespace {

using ephemeris::CelestialBody;

// Same body set as ForceField::n_body_perturbation(): Mercury..Neptune and
// the Moon (last, used only with include_moon); no Pluto.
constexpr CelestialBody kPerturbingBodies[] = {
    CelestialBody::MERCURY, CelestialBody::VENUS,   CelestialBody::EARTH,
    CelestialBody::MARS,    CelestialBody::JUPITER, CelestialBody::SATURN,
    CelestialBody::URANUS,  CelestialBody::NEPTUNE, CelestialBody::MOON};

constexpr double kMetresPerAu = constants::AU * constants::METERS_PER_KM;

// PPN 1PN correction with beta=gamma=1 (standard GR), inputs and output in
// AU/day units
Eigen::Vector3d relativistic_correction_1pn(const Eigen::Vector3d& r_au,
                                            const Eigen::Vector3d& v_au_d,
                                            double gm_au3_d2) {
    const double r_mag = r_au.norm();
    const double c2 = constants::SPEED_OF_LIGHT_AU_PER_DAY *
                      constants::SPEED_OF_LIGHT_AU_PER_DAY;
    // term1 = 4*mu/r - v^2, term2 = 4*(r.v)
    const double term1 =
        PPN_MU_OVER_R_COEFFICIENT * gm_au3_d2 / r_mag - v_au_d.squaredNorm();
    const double term2 = PPN_R_DOT_V_COEFFICIENT * r_au.dot(v_au_d);
    return (gm_au3_d2 / (c2 * r_mag * r_mag * r_mag)) *
           (term1 * r_au + term2 * v_au_d);
}

/// @p r divided by the cube of its length.
static Eigen::Vector3d over_cube(const Eigen::Vector3d& r) {
    const double r_norm = r.norm();
    return r / (r_norm * r_norm * r_norm);
}

/// State vectors [AU, AU/day] of @p states, one after the other.
static Eigen::VectorXd stacked_state(
    const std::vector<MultiBodyState>& states) {
    Eigen::VectorXd y(states.size() * STATE_SIZE);
    for (size_t i = 0; i < states.size(); ++i)
        y.segment<STATE_SIZE>(i * STATE_SIZE) =
            state_vector_au(states[i].position, states[i].velocity);
    return y;
}

/// The bodies of @p initial_states at the state vectors stacked in @p y.
static std::vector<MultiBodyState> unstacked_states(
    const std::vector<MultiBodyState>& initial_states,
    const Eigen::VectorXd& y) {
    std::vector<MultiBodyState> results;
    results.reserve(initial_states.size());
    for (size_t i = 0; i < initial_states.size(); ++i)
        results.push_back(body_state_from_au(
            initial_states[i], y.segment<STATE_SIZE>(i * STATE_SIZE)));
    return results;
}

}  // namespace

MultiBodyPropagator::MultiBodyPropagator(
    std::shared_ptr<Integrator> integrator,
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris)
    : integrator_(std::move(integrator)), ephemeris_(std::move(ephemeris)) {}

std::vector<Eigen::Vector3d>
MultiBodyPropagator::Dynamics::perturber_positions_au(
    const time::EpochTDB& epoch) const {
    std::vector<Eigen::Vector3d> planet_pos;
    if (!ephemeris) return planet_pos;
    const size_t n_perturbers = include_moon ? std::size(kPerturbingBodies)
                                             : std::size(kPerturbingBodies) - 1;
    const Eigen::Vector3d sun_ssb_au =
        ephemeris->getSunBarycentricPosition(epoch).to_eigen_si() /
        kMetresPerAu;
    for (size_t i = 0; i < n_perturbers; ++i) {
        const Eigen::Vector3d p_ssb_au =
            ephemeris->getPosition(kPerturbingBodies[i], epoch).to_eigen_si() /
            kMetresPerAu;
        planet_pos.push_back(p_ssb_au - sun_ssb_au);
    }
    return planet_pos;
}

void MultiBodyPropagator::Dynamics::add_mutual(
    size_t i, const Eigen::Vector3d& r1, const Eigen::VectorXd& y,
    math::CompensatedSum& acc) const {
    for (size_t j = 0; j < n_bodies; ++j) {
        if (i == j) continue;
        const Eigen::Vector3d dist =
            r1 - y.segment<SPACE_DIMENSIONS>(j * STATE_SIZE);
        const double d_norm = dist.norm();
        if (d_norm > MIN_BODY_SEPARATION_AU)
            acc.add(-gms[j] * dist / (d_norm * d_norm * d_norm));
    }
}

void MultiBodyPropagator::Dynamics::add_planetary(
    const Eigen::Vector3d& r1, const std::vector<Eigen::Vector3d>& planet_pos,
    math::CompensatedSum& acc) const {
    for (size_t p = 0; p < planet_pos.size(); ++p)
        acc.add(ephemeris::PlanetaryEphemeris::planet_gm(kPerturbingBodies[p]) *
                (-over_cube(r1 - planet_pos[p]) - over_cube(planet_pos[p])));
}

Eigen::Vector3d MultiBodyPropagator::Dynamics::acceleration(
    size_t i, const Eigen::VectorXd& y,
    const std::vector<Eigen::Vector3d>& planet_pos) const {
    const Eigen::Vector3d r1 = y.segment<SPACE_DIMENSIONS>(i * STATE_SIZE);
    const Eigen::Vector3d v1 =
        y.segment<SPACE_DIMENSIONS>(i * STATE_SIZE + SPACE_DIMENSIONS);
    const double r1_norm = r1.norm();
    // Solar term, then mutual and planetary terms with Kahan compensation.
    math::CompensatedSum acc{-gm_sun * r1 / (r1_norm * r1_norm * r1_norm)};
    add_mutual(i, r1, y, acc);
    add_planetary(r1, planet_pos, acc);
    if (include_relativity)
        acc.sum += relativistic_correction_1pn(r1, v1, gm_sun);
    return acc.sum;
}

Eigen::VectorXd MultiBodyPropagator::Dynamics::operator()(
    double t_sec, const Eigen::VectorXd& y) const {
    // Units of y: AU and AU/day
    Eigen::VectorXd dy(n_bodies * STATE_SIZE);
    const double t_mjd =
        t0_ephemeris.mjd() + t_sec / constants::SECONDS_PER_DAY;
    const auto planet_pos =
        perturber_positions_au(time::EpochTDB::from_mjd(t_mjd));
    for (size_t i = 0; i < n_bodies; ++i) {
        const size_t first = i * STATE_SIZE;
        dy.segment<SPACE_DIMENSIONS>(first) =
            y.segment<SPACE_DIMENSIONS>(first + SPACE_DIMENSIONS) /
            constants::SECONDS_PER_DAY;
        dy.segment<SPACE_DIMENSIONS>(first + SPACE_DIMENSIONS) =
            acceleration(i, y, planet_pos) /
            (constants::SECONDS_PER_DAY * constants::SECONDS_PER_DAY);
    }
    return dy;
}

std::vector<MultiBodyState> MultiBodyPropagator::propagate(
    const std::vector<MultiBodyState>& initial_states,
    time::EpochTDB start_time, time::EpochTDB target_time) {
    if (initial_states.empty()) return {};
    Dynamics dynamics{
        constants::GMS, {}, initial_states.size(), start_time, ephemeris_};
    for (const auto& body : initial_states)
        dynamics.gms.push_back(body.gm.to_au3_d2());
    const double tf_sec =
        (target_time.mjd() - start_time.mjd()) * constants::SECONDS_PER_DAY;
    return unstacked_states(
        initial_states,
        integrator_->integrate(dynamics, stacked_state(initial_states), 0.0,
                               tf_sec));
}

}  // namespace astdyn::propagation
