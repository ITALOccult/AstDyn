/**
 * @file OccultationUncertainty.cpp
 * @brief OccultationLogic::apply_uncertainty (SCOPE): the orbit covariance
 *        transported to the event with Phi AND Psi, projected on the plane
 *        of sky, plus the star's own uncertainty.
 */
#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/ephemeris/CelestialBody.hpp"
#include "astdyn/propagation/ForceField.hpp"

#include "OccultationStarErrors.hpp"
#include "OccultationUncertainty.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <memory>

namespace astdyn::astrometry {

namespace {

using occultation::Transport;
using occultation::UncertaintyGeometry;

/// The nominal trajectory uses the SAME forces as the path: with relativity
/// and the massive asteroids off it drifted ~15 km from the path over 18
/// months on (3830). AstDynEngine::covariance_forces() keeps the top-level
/// SPK override of AstDynEngine::update_propagator: copying it
/// unconditionally emptied the SPK put in propagator_settings, and every
/// perturber without an SPK position was lost.

/// Integrator precision as a measurable knob (AAS step metric).
double transport_precision() {
    double precision = occultation::DEFAULT_STT_PRECISION;
    if (const char* text = std::getenv("ASTDYN_STT_PRECISION"))
        precision = std::atof(text);
    return precision;
}

/// The state transition MATRIX alone is the linear theory; the tensor adds
/// Psi, which is what makes the bias, the skewness and the index N
/// computable at all.
Transport transport(const UncertaintyInputs& inputs, time::EpochTDB t_ca,
                    AstDynEngine& engine) {
    auto force = std::make_shared<propagation::ForceField>(
        engine.covariance_forces(), engine.getEphemeris());
    propagation::StateTransitionTensor stt(force, transport_precision());
    Transport tr = stt.propagate(inputs.initial_state, t_ca);
    if (!engine.config().stm.is_transport_with_integrator) return tr;
    // Psi stays the tensor's: a second-order correction, while Phi and the
    // nominal state come from the propagation's integrator and forces.
    const auto linear = engine.transition_matrix(inputs.initial_state, t_ca);
    tr.phi = linear.phi;
    tr.final_state = linear.final_state;
    return tr;
}

/// Direction of @p star at @p t, on equatorial axes.
Vector3d star_direction_eq(const catalog::Star& star, const time::EpochTDB& t) {
    const auto place = star.predict_at(t);
    const double ra = place.ra().to_rad(), dec = place.dec().to_rad();
    return {std::cos(dec) * std::cos(ra), std::cos(dec) * std::sin(ra),
            std::sin(dec)};
}

/// PlanetaryEphemeris states are J2000 EQUATORIAL while the tensor works in
/// the ecliptic: once stripped to bare Eigen a mixed subtraction compiles,
/// and it once scaled the whole ellipse by 1.6. Rotating the EQUATORIAL POLE
/// too, and using it as the roll reference, makes the basis exactly
/// (alpha*, delta) in ecliptic components, so Gaia's C_star adds as is.
UncertaintyGeometry event_geometry(const Transport& tr,
                                   const OccultationParameters& params,
                                   const catalog::Star& star,
                                   const AstDynEngine& engine) {
    UncertaintyGeometry g;
    g.eq2ecl = coordinates::ReferenceFrame::j2000_to_ecliptic();
    const auto x_ast = tr.final_state.to_eigen_au_aud();
    const auto earth = engine.getEphemeris()->getState(
        ephemeris::CelestialBody::EARTH, params.t_ca);
    g.r_ast = x_ast.head<SPACE_DIMENSIONS>();
    g.v_ast = x_ast.tail<SPACE_DIMENSIONS>();
    g.r_obs = g.eq2ecl * earth.to_eigen_au_aud().head<SPACE_DIMENSIONS>();
    g.s_hat = g.eq2ecl * star_direction_eq(star, params.t_ca);
    g.basis = tangent_basis(g.s_hat, g.eq2ecl * Vector3d::UnitZ());
    return g;
}

/// Cross-track: perpendicular to the shadow motion (dxi/dt, deta/dt), the
/// only direction where the uncertainty displaces the path.
Eigen::Vector2d cross_track_direction(const OccultationParameters& params) {
    const double vx = params.dxi_dt.to_ms(), vy = params.deta_dt.to_ms();
    const double vn = std::hypot(vx, vy);
    return (vn > 0.0) ? Eigen::Vector2d(-vy / vn, vx / vn)
                      : Eigen::Vector2d(1.0, 0.0);
}

/// 1-sigma error ellipse; PA from north (delta) towards east (alpha*).
void set_error_ellipse(OccultationParameters& params,
                       const Eigen::Matrix2d& c_total) {
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> es(c_total);
    if (es.info() != Eigen::Success) return;
    const double l0 = std::max(es.eigenvalues()(0), 0.0);
    const double l1 = std::max(es.eigenvalues()(1), 0.0);
    params.err_major = Angle::from_rad(std::sqrt(l1));
    params.err_minor = Angle::from_rad(std::sqrt(l0));
    const Eigen::Vector2d v = es.eigenvectors().col(1);
    params.err_pa = Angle::from_rad(std::atan2(v(0), v(1)));
}

/// Cross-track sigma and second-order bias (Eq. 14, identically zero in
/// the linear theory): angles turned into distances at the object.
void set_cross_track(OccultationParameters& params, const Moments& m,
                     const Eigen::Matrix2d& c_total, double rho_au) {
    const Eigen::Vector2d n_hat = cross_track_direction(params);
    const double au_km = constants::AU;
    const double sig_n_rad = std::sqrt(n_hat.transpose() * c_total * n_hat);
    params.cross_track_uncertainty =
        physics::Distance::from_km(sig_n_rad * rho_au * au_km);
    params.bias_cross_track =
        physics::Distance::from_km(n_hat.dot(m.bias) * rho_au * au_km);
}

/// The orbit's covariance at its epoch and the star's at the event.
struct EventCovariances {
    const decltype(UncertaintyInputs::covariance_t0)& orbit_t0;
    std::optional<Eigen::Matrix2d> star;
};

/// Orbit and star covariances simply add: they are independent (Eq. 17).
void set_plane_of_sky_errors(OccultationParameters& params,
                             const EventCovariances& covariances,
                             const UncertaintyGeometry& g,
                             const Transport& tr) {
    const auto cm = composite_map(projection_maps(g.r_ast, g.basis, g.r_obs),
                                  tr.phi, tr.psi);
    const auto m = moments(cm, covariances.orbit_t0);
    Eigen::Matrix2d c_total = m.C_xi;
    if (covariances.star) c_total += *covariances.star;
    set_cross_track(params, m, c_total, (g.r_ast - g.r_obs).norm());
    set_error_ellipse(params, c_total);
    // Available a priori, without a Monte Carlo.
    params.nonlinearity_index = nonlinearity_index(
        cm, covariances.orbit_t0, cross_track_direction(params));
}

}  // namespace

void OccultationLogic::apply_uncertainty(OccultationParameters& params,
                                         const UncertaintyInputs& inputs,
                                         AstDynEngine& engine) {
    const auto tr = transport(inputs, params.t_ca, engine);
    occultation::report_propagation(inputs.initial_state, params, tr);
    const auto geometry = event_geometry(tr, params, inputs.star, engine);
    const auto gap = occultation::geometric_axis_gap(geometry, params);
    occultation::report_light_time_gap(geometry, params, gap, engine);
    const EventCovariances covariances{
        inputs.covariance_t0,
        occultation::star_covariance(
            inputs.star, params.t_ca,
            engine.config().occultation_settings.star_options)};
    params.is_star_error_missing = !covariances.star;
    set_plane_of_sky_errors(params, covariances, geometry, tr);
}

}  // namespace astdyn::astrometry
