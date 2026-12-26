/**
 * @file Residuals.cpp
 * @brief Implementation of observation residual calculations
 * @author ITALOccult AstDyn Team
 * @date 2025-11-24
 */

#include "astdyn/orbit_determination/Residuals.hpp"

#include <algorithm>
#include <cmath>

#include "ResidualsConstants.hpp"
#include "ResidualGeometry.hpp"
#include "ResidualScores.hpp"
#include "astdyn/astrometry/AstrometricCorrections.hpp"
#include "astdyn/astrometry/Photocentre.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/observations/GaiaSSOConstants.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"
#include "astdyn/propagation/Propagator.hpp"
#include "astdyn/time/TimeScale.hpp"
#include "astdyn/core/Instantiation.hpp"

namespace astdyn::orbit_determination {

using namespace astdyn::observations;
using namespace residuals_constants;

namespace {

using GcrfPosition = math::Vector3<core::GCRF, physics::Distance>;

std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris_or_default(
    const std::shared_ptr<ephemeris::PlanetaryEphemeris>& ephemeris) {
    return ephemeris ? ephemeris
                     : std::make_shared<ephemeris::PlanetaryEphemeris>();
}

std::vector<time::EpochTDB> tdb_times(
    const std::vector<OpticalObservation>& observations) {
    std::vector<time::EpochTDB> target_times;
    target_times.reserve(observations.size());
    for (const auto& obs : observations)
        target_times.push_back(time::to_tdb(obs.time));
    return target_times;
}

void append_residual(std::vector<ObservationResidual>& residuals,
                     const std::optional<ObservationResidual>& residual) {
    if (residual) residuals.push_back(*residual);
}

template <typename Frame>
GcrfPlace gcrf_place(const physics::CartesianStateTyped<Frame>& state) {
    using coordinates::ReferenceFrame;
    return {ReferenceFrame::transform_pos<Frame, core::GCRF>(state.position,
                                                             state.epoch),
            ReferenceFrame::transform_vel<Frame, core::GCRF>(
                state.position, state.velocity, state.epoch)};
}

/// Stellar aberration (special relativity); vel in m/s.
Eigen::Vector3d aberrated(const Eigen::Vector3d& eval_dir,
                          const Eigen::Vector3d& eval_vel) {
    const Eigen::Vector3d beta = eval_vel / (physics::SpeedOfLight::to_ms());
    if (!(beta.squaredNorm() < 1.0)) return eval_dir;
    const double gamma = 1.0 / std::sqrt(1.0 - beta.squaredNorm());
    const double beta_dot_u = beta.dot(eval_dir);
    const Eigen::Vector3d num = (1.0 / gamma) * eval_dir + beta +
                                (gamma / (1.0 + gamma) * beta_dot_u) * beta;
    return (num / (1.0 + beta_dot_u)).normalized();
}

/// The object where it was when the light the observer sees left it, by
/// fixed-point iteration on the light time.
template <typename Ephemeris>
static GcrfPlace settled_place(const LightTimeGeometry& geometry,
                               Ephemeris& ephemeris) {
    time::TimeDuration tau = time::TimeDuration::zero();
    GcrfPlace retarded = geometry.object;
    for (int iter = 0; iter < LIGHT_TIME_MAX_ITERATIONS; ++iter) {
        const double tau_new_s =
            light_time_s(retarded.position, geometry.observer_position);
        if (iter > 0 &&
            std::abs(tau_new_s - tau.to_seconds()) < LIGHT_TIME_TOLERANCE_S)
            break;
        tau = time::TimeDuration::from_seconds(tau_new_s);
        retarded.position = emitted_position(geometry, ephemeris, tau);
    }
    return retarded;
}

}  // namespace

bool is_gaia_astrometry(const OpticalObservation& obs) {
    return obs.observatory_code == GAIA_FPR_STATION &&
           obs.space_observer_gcrf.has_value();
}

template <typename Frame>
ResidualGeometry<Frame>::ResidualGeometry(
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris,
    std::shared_ptr<astdyn::propagation::Propagator> propagator)
    : ephemeris_(ephemeris), propagator_(propagator) {}

// With a propagator the states come from one propagate_ephemeris pass (the
// batch path); without, the two-body fallback uses the given state.
template <typename Frame>
std::vector<ObservationResidual> ResidualCalculator<Frame>::compute_residuals(
    const std::vector<OpticalObservation>& observations,
    const physics::CartesianStateTyped<Frame>& state) const {
    std::vector<ObservationResidual> residuals;
    residuals.reserve(observations.size());
    if (!propagator_) {
        for (const auto& obs : observations)
            append_residual(residuals, compute_residual(obs, state));
        return residuals;
    }
    auto states =
        propagator_->propagate_ephemeris(state, tdb_times(observations));
    for (size_t i = 0; i < observations.size(); ++i)
        append_residual(residuals,
                        compute_residual(observations[i], states[i]));
    return residuals;
}

template <typename Frame>
std::vector<ObservationResidual> ResidualCalculator<Frame>::batch_compute(
    const std::vector<OpticalObservation>& observations,
    const physics::CartesianStateTyped<Frame>& state) const {
    return compute_residuals(observations, state);
}

template <typename Frame>
std::optional<ObservationResidual> ResidualCalculator<Frame>::compute_residual(
    const OpticalObservation& obs,
    const physics::CartesianStateTyped<Frame>& state) const {
    const auto observer = observer_place(obs);
    if (!observer) return std::nullopt;
    const GcrfPlace object =
        retarded_place(gcrf_place(state), *observer, time::to_tdb(obs.time));
    const Topocentric topocentric = topocentric_of(object, *observer);
    return residual_of(
        obs, topocentric,
        apparent_place(observed_direction(obs, topocentric, *observer),
                       *observer));
}

// Ground positions are measured against stars that are bent too; Gaia's are
// absolute, so the ~4 mas of the asteroid's own deflection stay in them. Left
// out, they moved Jupiter Trojans by ~100 mas a few years after the Gaia arc.
template <typename Frame>
Eigen::Vector3d ResidualGeometry<Frame>::observed_direction(
    const OpticalObservation& obs, const Topocentric& topocentric,
    const GcrfPlace& observer) const {
    const bool has_photocentre = gaia_photocentre_radius_m_ > 0.0;
    if (!is_gaia_astrometry(obs) ||
        !(gaia_light_deflection_ || has_photocentre))
        return topocentric.direction;
    const Eigen::Vector3d to_sun_m = -observer.position.to_eigen_si();
    Eigen::Vector3d place_m = topocentric.direction * topocentric.range_m;
    if (has_photocentre)
        place_m += astrometry::photocentre_offset_m(place_m, to_sun_m,
                                                    gaia_photocentre_radius_m_);
    return gaia_light_deflection_
               ? astrometry::deflected_finite_source(place_m, to_sun_m)
               : place_m.normalized();
}

template <typename Frame>
std::optional<GcrfPlace> ResidualGeometry<Frame>::observer_place(
    const OpticalObservation& obs) const {
    auto position = get_observer_position(obs);
    if (!position) return std::nullopt;
    auto velocity = get_observer_velocity(obs);
    if (!velocity) return std::nullopt;
    return GcrfPlace{*position, *velocity};
}

// r(t - tau) = r(t) - v_ast * tau: the asteroid where it was when the light
// left. Only its own velocity: the observer's belongs to stellar aberration,
// which an astrometric position does not carry. (Adding v_obs here and
// undoing it with the aberration step gave the right answer only while both
// were on; one alone was 16".) Both vectors are heliocentric but at two
// instants, and the Sun moves ~11 m/s around the barycentre meanwhile: ~20 km
// over a main-belt light time, the -12 mas common RA offset against AstDyS on
// (3830).
template <typename Frame>
GcrfPlace ResidualGeometry<Frame>::retarded_place(const GcrfPlace& object,
                                                  const GcrfPlace& observer,
                                                  time::EpochTDB t_obs) const {
    if (!light_time_correction_) return object;
    const auto sun_eph = ephemeris_or_default(ephemeris_);
    return settled_place(
        {object, observer.position, t_obs,
         sun_eph->getSunBarycentricPosition(t_obs).to_eigen_si()},
        *sun_eph);
}

template <typename Frame>
ApparentPlace ResidualGeometry<Frame>::apparent_place(
    const Eigen::Vector3d& direction, const GcrfPlace& observer) const {
    Eigen::Vector3d eval_dir = direction;
    // Relativistic Light Bending (Sun): ERFA's form, away from the Sun by
    // 2GM/(c^2 d) cot(psi/2).
    if (light_deflection_)
        eval_dir = astrometry::deflessione_relativistica(
                       eval_dir, -observer.position.to_eigen_si())
                       .normalized();
    if (aberration_correction_)
        eval_dir = aberrated(eval_dir, observer.velocity.to_eigen_si());
    double dec_rad = std::asin(eval_dir.z());
    double ra_rad = std::atan2(eval_dir.y(), eval_dir.x());
    return {astrometry::RightAscension(astrometry::Angle::from_rad(ra_rad)),
            astrometry::Declination(astrometry::Angle::from_rad(dec_rad))};
}

// The Earth's heliocentric GCRF position plus the site (or the space
// observer) geocentric offset; an unknown site is reduced from the geocentre.
template <typename Frame>
std::optional<math::Vector3<core::GCRF, physics::Distance>>
ResidualGeometry<Frame>::get_observer_position(
    const OpticalObservation& obs) const {
    auto earth_state =
        ephemeris_or_default(ephemeris_)
            ->getState(ephemeris::CelestialBody::EARTH, time::to_tdb(obs.time));
    GcrfPosition earth_center_vec = earth_state.position;
    if (obs.space_observer_gcrf)
        return earth_center_vec + *obs.space_observer_gcrf;
    const auto& obs_db = observations::ObservatoryDatabase::getInstance();
    auto obs_info_opt = obs_db.getObservatory(obs.observatory_code);
    if (!obs_info_opt) return earth_center_vec;
    auto obs_gcrf = obs_info_opt->getPositionGCRF(obs.time);
    return earth_center_vec + GcrfPosition::from_si(obs_gcrf.x_si(),
                                                    obs_gcrf.y_si(),
                                                    obs_gcrf.z_si());
}

template <typename Frame>
std::optional<math::Vector3<core::GCRF, physics::Velocity>>
ResidualGeometry<Frame>::get_observer_velocity(
    const OpticalObservation& obs) const {
    auto earth_state =
        ephemeris_or_default(ephemeris_)
            ->getState(ephemeris::CelestialBody::EARTH, time::to_tdb(obs.time));
    return earth_state.velocity;
}

template <typename Frame>
ResidualStatistics ResidualCalculator<Frame>::compute_statistics(
    const std::vector<ObservationResidual>& residuals, int num_parameters) {
    ResidualStatistics stats;
    stats.num_observations = residuals.size();
    stats.num_outliers = 0;
    stats.max_abs_ra = astrometry::Angle::zero();
    stats.max_abs_dec = astrometry::Angle::zero();
    const ResidualSums sums = accumulated_residuals(residuals, stats);
    if (sums.accepted_count > 0)
        fill_rms(stats, sums, num_parameters);
    else
        clear_rms(stats);
    return stats;
}

template <typename Frame>
int ResidualCalculator<Frame>::identify_outliers(
    std::vector<ObservationResidual>& residuals, double sigma_threshold) {
    int outliers_found = 0;
    for (auto& res : residuals) {
        if (res.outlier || !res.is_outlier(sigma_threshold)) continue;
        res.outlier = true;
        outliers_found++;
    }
    return outliers_found;
}

// Explicit instantiations
ASTDYN_INSTANTIATE_CLASS(ResidualCalculator<core::GCRF>);
ASTDYN_INSTANTIATE_CLASS(ResidualCorrections<core::GCRF>);
ASTDYN_INSTANTIATE_CLASS(ResidualGeometry<core::GCRF>);
ASTDYN_INSTANTIATE_CLASS(ResidualCalculator<core::ECLIPJ2000>);
ASTDYN_INSTANTIATE_CLASS(ResidualCorrections<core::ECLIPJ2000>);
ASTDYN_INSTANTIATE_CLASS(ResidualGeometry<core::ECLIPJ2000>);

}  // namespace astdyn::orbit_determination
