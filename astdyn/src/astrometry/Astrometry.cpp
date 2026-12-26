#include "astdyn/astrometry/Astrometry.hpp"

#include <cmath>
#include <expected>
#include <mutex>
#include <unordered_map>

#include "AstrometryConstants.hpp"
#include "AstrometryLightTime.hpp"
#include "AstrometryPlaces.hpp"
#include "astdyn/AstDynEngine.hpp"
#include "astdyn/astrometry/AstrometricCorrections.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/ephemeris/DE441Provider.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"
#include "astdyn/time/TimeScale.hpp"
#include "astdyn/core/ProcessWide.hpp"

namespace astdyn::astrometry {

namespace {

using light_time::light_time_corrected_position;

/// Shadow axis and the east and north directions of the fundamental
/// plane.
struct FundamentalPlane {
    Eigen::Vector3d s_hat;
    Eigen::Vector3d u_hat;
    Eigen::Vector3d v_hat;
};

FundamentalPlane fundamental_plane(const StarDirectionRad& star) {
    const double ra = star.ra_rad;
    const double dec = star.dec_rad;
    Eigen::Vector3d s_hat(std::cos(dec) * std::cos(ra),
                          std::cos(dec) * std::sin(ra), std::sin(dec));
    Eigen::Vector3d u_hat = Eigen::Vector3d(-std::sin(ra), std::cos(ra), 0.0);
    return {s_hat, u_hat, s_hat.cross(u_hat)};
}

// Shadow velocity in the fundamental plane, with the Earth centre at rest
// for a 1-sigma report; km/s to match the covariance.
Eigen::Vector3d cross_track_direction(const FundamentalPlane& plane,
                                      const Eigen::Vector3d& velocity_eq) {
    Eigen::Vector3d v_km_s = velocity_eq / reduction::METERS_PER_KM;
    double vx = v_km_s.dot(plane.u_hat);
    double vy = v_km_s.dot(plane.v_hat);
    double v_mag_fp = std::sqrt(vx * vx + vy * vy);
    Eigen::Vector3d v_path_fp =
        (vx * plane.u_hat + vy * plane.v_hat) / v_mag_fp;
    return plane.s_hat.cross(v_path_fp).normalized();
}

/// Equatorial vector from the observer of @p request to the asteroid, at
/// the time its light left.
Eigen::Vector3d topocentric_rho_eq(
    const light_time::LightTimeRequest& request, const AstDynConfig& engine_cfg,
    const std::shared_ptr<ephemeris::DE441Provider>& de441) {
    const Eigen::Vector3d ast_pos_helio =
        light_time_corrected_position(request, engine_cfg, de441);
    const auto rho_ecl = places::topocentric_rho_ecl(
        ast_pos_helio, request.observer_helio_ecl_m);
    const auto rho_eq = places::equatorial_of(rho_ecl);
    if (engine_cfg.verbose) places::print_direction(rho_ecl, rho_eq);
    return rho_eq;
}

/// The DE files already opened, by path.
struct OpenedEphemerides {
    std::mutex mutex;
    std::unordered_map<std::string, std::shared_ptr<ephemeris::DE441Provider>>
        by_path;
};

std::shared_ptr<ephemeris::DE441Provider> opened_ephemeris(
    const std::string& path) {
    auto& opened = core::process_wide<OpenedEphemerides>();
    std::lock_guard lock(opened.mutex);
    if (!opened.by_path.contains(path))
        opened.by_path[path] = std::make_shared<ephemeris::DE441Provider>(path);
    return opened.by_path[path];
}

}  // namespace

std::shared_ptr<::astdyn::ephemeris::DE441Provider>
AstrometryReducer::sync_ephemeris(const std::string& path) {
    if (path.empty()) return nullptr;
    const auto provider = opened_ephemeris(path);
    // Set global provider outside the cache lock. Callers should prefer using
    // the returned provider directly rather than relying on the global state.
    ::astdyn::ephemeris::PlanetaryEphemeris::setGlobalProvider(provider);
    return provider;
}

Eigen::Vector3d AstrometryReducer::compute_earth_helio(
    std::shared_ptr<::astdyn::ephemeris::DE441Provider> de441,
    const time::EpochTDB& t_obs) {
    auto p_earth =
        de441->getPosition(::astdyn::ephemeris::CelestialBody::EARTH, t_obs);
    auto p_sun =
        de441->getPosition(::astdyn::ephemeris::CelestialBody::SUN, t_obs);
    auto r_gcrf = math::Vector3<core::GCRF, physics::Distance>::from_si(
        p_earth.x_si() - p_sun.x_si(), p_earth.y_si() - p_sun.y_si(),
        p_earth.z_si() - p_sun.z_si());
    return coordinates::ReferenceFrame::transform_pos<core::GCRF,
                                                      core::ECLIPJ2000>(r_gcrf)
        .to_eigen_si();
}

std::expected<AstrometricObservation, AstrometryError>
AstrometryReducer::compute_observation(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial,
    const ObservationEpochs& epochs, const AstDynConfig& e_cfg,
    const AstrometricSettings& a_cfg) {
    auto de441 = sync_ephemeris(e_cfg.ephemeris_file);
    if (!de441) return std::unexpected(AstrometryError::EphemerisUnavailable);
    const Eigen::Vector3d earth_helio =
        compute_earth_helio(de441, epochs.observation);
    const Eigen::Vector3d ast_pos = light_time_corrected_position(
        {initial, epochs, earth_helio}, e_cfg, de441);
    return finalize_observation(places::geocentric_corrected(
        places::equatorial_of(ast_pos - earth_helio), *de441,
        epochs.observation, a_cfg));
}

std::expected<AstrometricObservation, AstrometryError>
AstrometryReducer::compute_observation_from_cartesian(
    const physics::CartesianStateTyped<core::GCRF>& initial,
    const ObservationEpochs& epochs, const AstDynConfig& e_cfg,
    const AstrometricSettings& a_cfg) {
    if (e_cfg.ephemeris_file.empty())
        return std::unexpected(AstrometryError::EphemerisUnavailable);
    using coordinates::ReferenceFrame;
    auto pos_ecl = ReferenceFrame::transform_pos<core::GCRF, core::ECLIPJ2000>(
        initial.position);
    auto vel_ecl = ReferenceFrame::transform_vel<core::GCRF, core::ECLIPJ2000>(
        initial.position, initial.velocity);
    auto cart_ecl = physics::CartesianStateTyped<core::ECLIPJ2000>(
        epochs.elements, pos_ecl, vel_ecl, initial.gm);
    return compute_observation(
        propagation::cartesian_to_keplerian<core::ECLIPJ2000>(cart_ecl), epochs,
        e_cfg, a_cfg);
}

Eigen::Vector3d TopocentricCorrections::observatory_offset_gcrf(
    const std::string& obs_code, time::EpochTDB t) {
    if (obs_code.empty() || obs_code == reduction::GEOCENTRE_CODE ||
        obs_code == reduction::BARYCENTRE_CODE)
        return Eigen::Vector3d::Zero();
    auto obs = observations::ObservatoryDatabase::getInstance().getObservatory(
        obs_code);
    if (!obs) return Eigen::Vector3d::Zero();
    return obs->getPositionGCRF(time::to_utc(t)).to_eigen_si();
}

std::expected<AstrometricObservation, AstrometryError>
AstrometryReducer::compute_topocentric_observation(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial,
    const ObservationEpochs& epochs, const std::string& obs_code,
    const AstDynConfig& engine_cfg) {
    auto de441 = sync_ephemeris(engine_cfg.ephemeris_file);
    if (!de441) return std::unexpected(AstrometryError::EphemerisUnavailable);
    const auto place = places::observer_place(
        *de441, epochs.observation,
        observatory_offset_gcrf(obs_code, epochs.observation));
    const Eigen::Vector3d observer = places::observer_helio_ecl_m(place);
    if (engine_cfg.verbose) places::print_observer(place, observer);
    return finalize_observation(places::topocentric_corrected(
        topocentric_rho_eq({initial, epochs, observer}, engine_cfg, de441),
        place,
        de441->getVelocity(ephemeris::CelestialBody::EARTH, epochs.observation)
            .to_eigen_si(),
        engine_cfg));
}

Eigen::Vector3d TopocentricCorrections::aberrazione_differenziale(
    const Eigen::Vector3d& rho_eq, const Eigen::Vector3d& earth_vel_eq) {
    return ::astdyn::astrometry::aberrazione_differenziale(rho_eq,
                                                           earth_vel_eq);
}

// sigma^2 = n^T P n, with P the position block of the covariance (km^2)
// and n the cross-track direction.
double TopocentricCorrections::compute_cross_track_uncertainty(
    const Covariance6& covariance_eq, const Eigen::Vector3d&,
    const Eigen::Vector3d& velocity_eq, const StarDirectionRad& star) {
    const Eigen::Vector3d cross_track_dir =
        cross_track_direction(fundamental_plane(star), velocity_eq);
    Eigen::Matrix3d P_pos =
        covariance_eq.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(0, 0);
    double sigma2 = cross_track_dir.transpose() * P_pos * cross_track_dir;
    return std::sqrt(sigma2);
}

Eigen::Vector3d TopocentricCorrections::deflessione_relativistica(
    const Eigen::Vector3d& rho_eq, const Eigen::Vector3d& earth_to_sun_eq) {
    return ::astdyn::astrometry::deflessione_relativistica(rho_eq,
                                                           earth_to_sun_eq);
}

AstrometricObservation AstrometryReducer::finalize_observation(
    const Eigen::Vector3d& rho_eq) {
    double r = rho_eq.norm();
    double ra = std::atan2(rho_eq(1), rho_eq(0));
    if (ra < 0) ra += constants::TWO_PI;
    double dec = std::asin(rho_eq(2) / r);
    AstrometricObservation obs;
    obs.ra = RightAscension::from_rad(ra);
    obs.dec = Declination::from_rad(dec);
    obs.distance = physics::Distance::from_m(r);
    return obs;
}

}  // namespace astdyn::astrometry
