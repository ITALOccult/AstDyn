/**
 * @file AstDynEngineQueries.cpp
 * @brief AstDynEngine: close approaches, MOID, apparent places and
 *        integration statistics of the current orbit.
 */
#include "astdyn/AstDynEngine.hpp"

#include "astdyn/AstDynEngineDefaults.hpp"
#include "astdyn/astrometry/Astrometry.hpp"
#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <optional>
#include <stdexcept>

namespace astdyn {

namespace {

/// The orbit as the legacy elements of the MOID calculator.
propagation::KeplerianElements legacy_elements(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& els) {
    propagation::KeplerianElements legacy;
    legacy.semi_major_axis = els.a.to_au();
    legacy.eccentricity = els.e;
    legacy.inclination = els.i.to_rad();
    legacy.longitude_ascending_node = els.node.to_rad();
    legacy.argument_perihelion = els.omega.to_rad();
    legacy.mean_anomaly = els.M.to_rad();
    legacy.gravitational_parameter = els.gm.to_au3_d2();
    return legacy;
}

/// Geocentric position of the observatory [m], zero for the geocentre,
/// the barycentre and unknown codes.
Eigen::Vector3d observatory_offset_gcrf(const std::string& obs_code,
                                        time::EpochTDB t) {
    if (obs_code.empty() || obs_code == "500" || obs_code == "@ssb")
        return Eigen::Vector3d::Zero();
    auto obs = observations::ObservatoryDatabase::getInstance().getObservatory(
        obs_code);
    if (!obs) return Eigen::Vector3d::Zero();
    return obs->getPositionGCRF(time::to_utc(t)).to_eigen_si();
}

}  // namespace

std::vector<close_approach::CloseApproach> AstDynEngine::find_close_approaches(
    time::EpochTDB start_time, time::EpochTDB end_time) {
    if (!has_orbit_) throw std::runtime_error("No orbit available");
    return ca_detector_->detect(current_orbit_, start_time, end_time);
}

double AstDynEngine::compute_moid(ephemeris::CelestialBody planet) {
    if (!has_orbit_) return engine_defaults::NO_ORBIT_MOID;
    const auto b_type = static_cast<close_approach::BodyType>(planet);
    return close_approach::MOIDCalculator::compute_moid(
        legacy_elements(current_orbit_), b_type);
}

ApparentPlace AstDynEngine::compute_asteroid_apparent_place(
    time::EpochTDB t_occult, const std::string& observatory_code) {
    if (!has_orbit_)
        throw std::runtime_error("No orbit available for apparent place");
    auto obs_res =
        astrometry::AstrometryReducer::compute_topocentric_observation(
            current_orbit_, current_orbit_.epoch, t_occult, observatory_code,
            config_);
    if (!obs_res)
        return {t_occult, astrometry::RightAscension::from_rad(0.0),
                astrometry::Declination::from_rad(0.0),
                physics::Distance::from_au(1.0)};
    return {t_occult, obs_res->ra, obs_res->dec, obs_res->distance};
}

ApparentPlace AstDynEngine::compute_star_apparent_place(
    const catalog::Star& star, time::EpochTDB t, const std::string& obs_code) {
    const Eigen::Vector3d obs_pos_gcrf = observatory_offset_gcrf(obs_code, t);
    std::optional<Eigen::Vector3d> observer_bary = std::nullopt;
    if (ephemeris_) {
        auto earth_h = ephemeris_->getState(ephemeris::CelestialBody::EARTH, t);
        auto earth_b = ephemeris_->heliocentricToBarycentric(earth_h, t);
        observer_bary = earth_b.position.to_eigen_si() + obs_pos_gcrf;
    }
    auto star_at_t = star.predict_at(t, observer_bary);
    return {t, star_at_t.ra(), star_at_t.dec(),
            physics::Distance::from_au(engine_defaults::STAR_DISTANCE_AU)};
}

double AstDynEngine::shadow_hamiltonian_drift() const {
    if (propagator_) {
        return propagator_->statistics().shadow_hamiltonian_drift;
    }
    return 0.0;
}

long AstDynEngine::total_force_evaluations() const {
    if (propagator_) {
        return static_cast<long>(propagator_->statistics().num_function_evals);
    }
    return 0;
}

}  // namespace astdyn
