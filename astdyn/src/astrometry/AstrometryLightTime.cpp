#include "AstrometryLightTime.hpp"

#include <algorithm>
#include <cstdlib>
#include <iomanip>
#include <iostream>

#include "AstrometryConstants.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/ephemeris/DE441Provider.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/propagation/AASIntegrator.hpp"
#include "astdyn/propagation/Propagator.hpp"
#include "astdyn/propagation/saba4_integrator.hpp"

namespace astdyn::astrometry::light_time {

namespace {

using namespace reduction;

// Any other integrator (RK4 is the engine default) is done with RKF78 at
// the configured tolerance. A fixed 1e-12 here put ioccultcalc 228 m and
// 21 ms away from the app (RKF78, 1e-14) on (420248) after 200 days.
std::shared_ptr<propagation::Integrator> make_integrator(
    const AstDynConfig& cfg) {
    switch (cfg.integrator_type) {
        case IntegratorType::AAS:
            return std::make_unique<propagation::AASIntegrator>(
                cfg.aas_precision,
                std::vector<double>{cfg.propagator_settings.central_body_gm});
        case IntegratorType::SABA4:
            return std::make_unique<propagation::SABA4Integrator>(
                std::max(MIN_SABA4_STEP_DAYS, cfg.initial_step_size),
                cfg.tolerance);
        default:
            return std::make_unique<propagation::RKF78Integrator>(
                cfg.initial_step_size, cfg.tolerance);
    }
}

std::shared_ptr<propagation::Propagator> make_propagator(
    const AstDynConfig& cfg,
    const std::shared_ptr<ephemeris::DE441Provider>& de441) {
    auto ephem = std::make_shared<ephemeris::PlanetaryEphemeris>();
    ephem->setProvider(de441);
    return std::make_shared<propagation::Propagator>(
        make_integrator(cfg), ephem, cfg.propagator_settings);
}

/// How far the Sun moves, relative to the barycentre, while the light
/// travels.
///
/// The asteroid is propagated heliocentric and the observer is
/// heliocentric, but at two different instants: subtracting them as they
/// are measures the asteroid from where the Sun is NOW instead of from
/// where it was when the light left. The Sun moves at ~11 m/s around the
/// barycentre, so over the ~1900 s of a main-belt light time the path
/// shifted by ~20 km.
Eigen::Vector3d sun_motion_during_light_time_ecl_m(
    const std::shared_ptr<ephemeris::DE441Provider>& de441,
    const time::EpochTDB& t_emit, const time::EpochTDB& t_obs) {
    const auto sun_emit =
        de441->getPosition(ephemeris::CelestialBody::SUN, t_emit);
    const auto sun_obs =
        de441->getPosition(ephemeris::CelestialBody::SUN, t_obs);
    const auto shift_gcrf =
        math::Vector3<core::GCRF, physics::Distance>::from_si(
            sun_emit.x_si() - sun_obs.x_si(), sun_emit.y_si() - sun_obs.y_si(),
            sun_emit.z_si() - sun_obs.z_si());
    return coordinates::ReferenceFrame::transform_pos<core::GCRF,
                                                      core::ECLIPJ2000>(
               shift_gcrf)
        .to_eigen_si();
}

void print_iteration(int i, double tau, const Eigen::Vector3d& p_ast,
                     const Eigen::Vector3d& observer) {
    constexpr double M_PER_AU = DEBUG_METERS_PER_AU;
    const Eigen::Vector3d g = p_ast - observer;
    std::cerr << std::fixed << std::setprecision(DEBUG_PRECISION)
              << "[LT] iter " << i
              << " tau=" << tau * constants::SECONDS_PER_DAY << " s\n"
              << "     ast elio ecl AU  " << p_ast.x() / M_PER_AU << " "
              << p_ast.y() / M_PER_AU << " " << p_ast.z() / M_PER_AU << "\n"
              << "     terra elio ecl   " << observer.x() / M_PER_AU << " "
              << observer.y() / M_PER_AU << " " << observer.z() / M_PER_AU
              << "\n"
              << "     rho              " << g.norm() / M_PER_AU << " AU\n";
}

/// The asteroid of a request, propagated to the times its light may have
/// left it.
struct EmittingBody {
    const LightTimeRequest& request;
    std::shared_ptr<ephemeris::DE441Provider> de441;
    std::shared_ptr<propagation::Propagator> propagator;
    physics::CartesianStateTyped<core::ECLIPJ2000> initial;

    /// Heliocentric ecliptic position [m] @p tau_days before the
    /// observation, from where the Sun is at the observation.
    Eigen::Vector3d position_before(double tau_days) const {
        const auto t_emit = time::EpochTDB::from_mjd(
            request.epochs.observation.mjd() - tau_days);
        const auto emitted = propagator->propagate_cartesian(initial, t_emit);
        return emitted.position.to_eigen_si() +
               sun_motion_during_light_time_ecl_m(de441, t_emit,
                                                  request.epochs.observation);
    }
};

}  // namespace

Eigen::Vector3d light_time_corrected_position(
    const LightTimeRequest& request, const AstDynConfig& cfg,
    const std::shared_ptr<ephemeris::DE441Provider>& de441) {
    const EmittingBody body{
        request, de441, make_propagator(cfg, de441),
        propagation::keplerian_to_cartesian(request.initial)};
    double tau = 0.0;
    Eigen::Vector3d p_ast;
    for (int i = 0; i < LIGHT_TIME_ITERATIONS; ++i) {
        p_ast = body.position_before(tau);
        tau = (p_ast - request.observer_helio_ecl_m).norm() /
              LIGHT_METERS_PER_DAY;
        if (std::getenv("ASTDYN_LT_DEBUG"))
            print_iteration(i, tau, p_ast, request.observer_helio_ecl_m);
    }
    return p_ast;
}

}  // namespace astdyn::astrometry::light_time
