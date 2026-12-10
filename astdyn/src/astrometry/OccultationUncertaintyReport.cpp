/**
 * @file OccultationUncertaintyReport.cpp
 * @brief Diagnostics of the plane-of-sky uncertainty: does the propagated
 *        orbit agree with the path the event was computed on?
 *
 * The shadow position in the parameters comes from the Chebyshev path; the
 * covariance is propagated from the AstDyS state. They are two different
 * orbit solutions (for 820987 they differ by 37 km), and a residual measured
 * against one and normalised with the other carries that disagreement too.
 * The comparison is made in the FUNDAMENTAL PLANE, not on the distance: a
 * propagation error is almost all along-track, which leaves the geocentric
 * distance nearly unchanged.
 */
#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"

#include "OccultationDebug.hpp"
#include "OccultationUncertainty.hpp"

#include <cmath>
#include <iostream>

namespace astdyn::astrometry::occultation {

namespace {

/// Shadow axis of a body at `rho` from the geocentre, km on the plane.
PlaneKm axis_km(const Vector3d& rho, const UncertaintyGeometry& geometry) {
    const Vector3d axis = rho - rho.dot(geometry.s_hat) * geometry.s_hat;
    return {axis.dot(geometry.basis[0]) * constants::AU,
            axis.dot(geometry.basis[1]) * constants::AU};
}

void print_position(const char* label, const Eigen::VectorXd& x) {
    std::cerr << "[scope]   " << label << " = (" << x(0) << ", " << x(1) << ", "
              << x(2) << ") AU   |" << label
              << "| = " << x.head<SPACE_DIMENSIONS>().norm() << "\n";
}

Vector3d sun_ecliptic_au(const UncertaintyGeometry& geometry,
                         const AstDynEngine& engine, time::EpochTDB t) {
    return geometry.eq2ecl *
           engine.getEphemeris()->getSunBarycentricPosition(t).to_eigen_si() /
           (constants::AU * constants::METERS_PER_KM);
}

/// Light time, days, and the body's position at emission. r(t_em) is
/// linear in the velocity at t_ca: over ~400 s the residual error is under
/// a kilometre, ample for a diagnostic. The ellipse is unaffected: the
/// sensitivity of the apparent position carries v/c ~ 1e-4.
struct EmissionPlace {
    double light_time_days;
    Vector3d r_app;
};

EmissionPlace emission_place(const UncertaintyGeometry& geometry,
                             const OccultationParameters& params,
                             const AstDynEngine& engine) {
    EmissionPlace place{0.0, geometry.r_ast};
    const Vector3d sun_at_tca = sun_ecliptic_au(geometry, engine, params.t_ca);
    for (int it = 0; it < LIGHT_TIME_ITERATIONS; ++it) {
        place.light_time_days = (place.r_app - geometry.r_obs).norm() /
                                constants::SPEED_OF_LIGHT_AU_PER_DAY;
        // heliocentric vectors at two instants: the Sun moves in between
        const auto t_emit =
            time::EpochTDB::from_mjd(params.t_ca.mjd() - place.light_time_days);
        place.r_app = geometry.r_ast - geometry.v_ast * place.light_time_days +
                      (sun_ecliptic_au(geometry, engine, t_emit) - sun_at_tca);
    }
    return place;
}

void print_light_time(const EmissionPlace& place,
                      const UncertaintyGeometry& geometry) {
    std::cerr << "[scope] tempo-luce "
              << place.light_time_days * constants::SECONDS_PER_DAY << " s ("
              << (place.r_app - geometry.r_obs).norm() << " AU)   |v| = "
              << geometry.v_ast.norm() * constants::AU /
                     constants::SECONDS_PER_DAY
              << " km/s\n";
}

}  // namespace

void report_propagation(
    const physics::CartesianStateTyped<core::ECLIPJ2000>& initial_state,
    const OccultationParameters& params, const Transport& transport) {
    if (!is_debug_enabled()) return;
    const double t0_mjd = initial_state.epoch.mjd();
    std::cerr << "[scope] propagazione: da MJD(TDB) " << t0_mjd << " a "
              << params.t_ca.mjd() << "  (dt = " << (params.t_ca.mjd() - t0_mjd)
              << " d)\n";
    print_position("r0", initial_state.to_eigen_au_aud());
    print_position("r1", transport.final_state.to_eigen_au_aud());
    std::cerr << "[scope]   confronta r1 con Horizons a JD "
              << (params.t_ca.mjd() + MJD_ZERO_JD) << " (@sun, ecliptic)\n";
}

PlaneKm geometric_axis_gap(const UncertaintyGeometry& geometry,
                           const OccultationParameters& params) {
    const PlaneKm stt = axis_km(geometry.r_ast - geometry.r_obs, geometry);
    const PlaneKm gap{stt.xi - params.xi_ca.to_km(),
                      stt.eta - params.eta_ca.to_km()};
    const double gap_km = std::hypot(gap.xi, gap.eta);
    if (gap_km > 1.0) {
        std::cerr << "[scope] STT vs path (geometrico) nel piano "
                     "fondamentale: "
                  << gap_km << " km   (dxi=" << gap.xi << " deta=" << gap.eta
                  << ")\n";
    }
    return gap;
}

void report_light_time_gap(const UncertaintyGeometry& geometry,
                           const OccultationParameters& params,
                           const PlaneKm& geometric_gap,
                           const AstDynEngine& engine) {
    const auto place = emission_place(geometry, params, engine);
    const PlaneKm stt = axis_km(place.r_app - geometry.r_obs, geometry);
    const double gap_km = std::hypot(stt.xi - params.xi_ca.to_km(),
                                     stt.eta - params.eta_ca.to_km());
    if (!is_debug_enabled() && !(gap_km > 1.0)) return;
    print_light_time(place, geometry);
    std::cerr << "[scope] asse d'ombra: STT (" << stt.xi << ", " << stt.eta
              << ") km  vs  path (" << params.xi_ca.to_km() << ", "
              << params.eta_ca.to_km() << ") km  ->  scarto " << gap_km << " km"
              << "   (senza correzione: "
              << std::hypot(geometric_gap.xi, geometric_gap.eta) << " km)\n";
}

}  // namespace astdyn::astrometry::occultation
