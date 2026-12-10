#ifndef ASTDYN_SRC_ASTROMETRY_OCCULTATION_UNCERTAINTY_HPP
#define ASTDYN_SRC_ASTROMETRY_OCCULTATION_UNCERTAINTY_HPP

/**
 * @file OccultationUncertainty.hpp
 * @brief Geometry of the plane-of-sky uncertainty (SCOPE) at the event, and
 *        the diagnostics comparing the propagated orbit with the path
 *        (internal to OccultationLogic).
 */

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/astrometry/OccultationCovariance.hpp"
#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/propagation/StateTransitionTensor.hpp"

namespace astdyn::astrometry::occultation {

using Transport = propagation::StateTransitionTensor::Result;

/// Event geometry in AU, ecliptic J2000.
struct UncertaintyGeometry {
    Matrix3d eq2ecl;     ///< equatorial to ecliptic rotation
    Vector3d r_ast;      ///< propagated (geometric) body position
    Vector3d v_ast;      ///< its velocity, AU/day
    Vector3d r_obs;      ///< geocentre
    Vector3d s_hat;      ///< star direction
    TangentBasis basis;  ///< (alpha*, delta) in ecliptic components
};

/// A point or an offset in the fundamental plane, km.
struct PlaneKm {
    double xi;
    double eta;
};

/// Debug only: the propagated state at both ends, to compare r1 with
/// Horizons at the SAME epoch instead of inferring it from the geometry.
void report_propagation(
    const physics::CartesianStateTyped<core::ECLIPJ2000>& initial_state,
    const OccultationParameters& params, const Transport& transport);

/// Geometric (no light-time) shadow axis of the propagated orbit minus the
/// path's, in the fundamental plane; reported when over 1 km.
[[nodiscard]] PlaneKm geometric_axis_gap(const UncertaintyGeometry& geometry,
                                         const OccultationParameters& params);

/// The same comparison with the body at the light EMISSION epoch, as the
/// path's astrometric place is; reported when over 1 km or in debug.
void report_light_time_gap(const UncertaintyGeometry& geometry,
                           const OccultationParameters& params,
                           const PlaneKm& geometric_gap,
                           const AstDynEngine& engine);

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_UNCERTAINTY_HPP
