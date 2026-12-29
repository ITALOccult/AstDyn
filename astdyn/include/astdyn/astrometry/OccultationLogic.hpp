#ifndef ASTDYN_ASTROMETRY_OCCULTATION_LOGIC_HPP
#define ASTDYN_ASTROMETRY_OCCULTATION_LOGIC_HPP

#include "astdyn/star/StarOptions.hpp"
#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/astrometry/ClosestApproachFinder.hpp"
#include <Eigen/Dense>
#include <functional>
#include <vector>
#include <string>
#include <memory>

namespace astdyn {
class AstDynEngine;
namespace ephemeris {
class PlanetaryEphemeris;
}
}  // namespace astdyn

namespace astdyn::astrometry {

/// Absolute magnitude H and slope parameter G (0.15 by convention when
/// unmeasured) of the IAU HG system.
struct HgParameters {
    double h_mag;
    double g;
};

/// Heliocentric and geocentric distances of the object, AU.
struct ObjectDistances {
    double r_au;
    double d_au;
};

/**
 * @brief Apparent magnitude in the IAU HG system.
 *
 *     V = H + 5 log10(r * delta) - 2.5 log10[(1-G) Phi1 + G Phi2]
 *     Phi_i = exp(-A_i tan(alpha/2)^B_i)
 *
 * Reported as -5.00 by Occult4 when unavailable -- NOT as zero, which would
 * claim an object brighter than Vega and wreck any magnitude drop computed from
 * it. The same convention is used here.
 *
 * @param alpha  Sun-object-Earth phase angle.
 */
[[nodiscard]] double hg_magnitude(const HgParameters& hg,
                                  const ObjectDistances& distances,
                                  Angle alpha);

/// A direction on the sky, equatorial (GCRF).
struct SkyDirection {
    RightAscension ra;
    Declination dec;
};

/// Geocentric place of the occulting body and its apparent hourly motion.
struct AsteroidSighting {
    SkyDirection place;
    physics::Distance distance;
    Angle dra_dt;   ///< per hour
    Angle ddec_dt;  ///< per hour
};

/// Star (astrometric, as seen from the Earth) and occulting body at an event.
struct EventDirections {
    SkyDirection star;
    AsteroidSighting asteroid;
};

/// Shadow axis on the fundamental plane at closest approach.
struct ShadowAtClosestApproach {
    physics::Distance xi_ca;
    physics::Distance eta_ca;
    physics::Distance impact_parameter;
    physics::Velocity shadow_velocity;
    physics::Velocity dxi_dt;
    physics::Velocity deta_dt;
};

/// Second and third order of the shadow motion.
struct ShadowCurvature {
    /// Termini di ordine superiore del moto dell'asse dell'ombra sul piano
    /// fondamentale, in m/s^2 e m/s^3. Il moto NON e' rettilineo: su due ore
    /// l'approssimazione lineare sbaglia di un centinaio di chilometri.
    /// Espansione usata: xi(t) = xi_ca + dxi_dt t + d2xi_dt2 t^2/2 + d3xi_dt3
    /// t^3/6
    double d2xi_dt2 = 0.0, d2eta_dt2 = 0.0;
    double d3xi_dt3 = 0.0, d3eta_dt3 = 0.0;
};

/// Direction, speed and time of closest approach.
struct EventGeometry {
    Angle position_angle;
    physics::Velocity relative_velocity_mag;
    time::EpochTDB t_ca;
};

/// Sun, Moon, shadow centre and sub-star point.
struct EventSky {
    Angle sun_altitude;
    Angle moon_altitude;
    Angle moon_dist;
    Angle center_lat;
    Angle center_lon;
    /// Sub-star point: where the star is at the zenith. This is the reference
    /// point of the fundamental plane, and what Occult4 stores in <Earth>;
    /// the shadow centre above is displaced from it by the impact parameter.
    /// GEOCENTRIC latitude: this is exactly the star's apparent declination,
    /// which is the convention Occult4 uses in <Earth>.
    Angle substar_lat;
    Angle substar_lon;
};

/// Star seen from the moving Earth, and sub-solar point.
struct EventApparentStar {
    /// The star as seen from the moving Earth (GCRS, annual aberration
    /// applied). The shadow falls along this direction: (xi, eta) are free of
    /// aberration, which shifts star and asteroid alike, but orienting the
    /// Earth under them is not. Without it the sub-star point sat ~20" off,
    /// 1.3 s of Earth rotation -- (316) Goberta's chords came 1 s early.
    RightAscension star_ra_apparent;
    Declination star_dec_apparent;
    bool has_apparent_star = false;
    /// Sub-solar point (geocentric). Occult4 carries it in <Earth> fields 3-4
    /// so that the day/night terminator can be drawn.
    Angle subsolar_lat;
    Angle subsolar_lon;
};

/// Magnitudes, daylight and apparent rate.
struct EventBrightness {
    double star_mag = 0.0;
    double mag_drop = 0.0;
    bool is_daylight = false;
    double total_apparent_rate = 0.0;  // arcsec/hr
};

/// Distances, phase and hourly rates of the object.
struct EventDistances {
    /// Geocentric distance of the occulting object at t_ca.
    physics::Distance geocentric_distance;
    /// Heliocentric distance and Sun-object-Earth phase angle at t_ca. Both are
    /// needed for the HG apparent magnitude, and neither is recoverable from
    /// the geocentric distance alone.
    physics::Distance heliocentric_distance;
    Angle phase_angle;
    /// Apparent hourly rates of the object. Kept separately from
    /// total_apparent_rate because the occelmnt format reports them apart, and
    /// dRA there is in SECONDS OF TIME per hour, not arcsec.
    double d_ra_arcsec_hr = 0.0;
    double d_dec_arcsec_hr = 0.0;
};

/// Duration, star, Moon phase and cross-track error.
struct EventCircumstances {
    time::TimeDuration max_duration;
    std::string star_id;
    double moon_phase = 0.0;  // 0.0 (new) to 1.0 (full)

    physics::Distance cross_track_uncertainty;
};

/// Error ellipse and second-order bias in the plane of sky.
struct EventSkyError {
    // ---- SCOPE: plane-of-sky uncertainty at the event ----
    /// A priori nonlinearity index N (Eq. 18): RMS of the second-order term
    /// over RMS of the first. Available WITHOUT a Monte Carlo. Around 1e-7 for
    /// a well-determined main-belt asteroid a few weeks out, i.e. the linear
    /// theory is exact and N says so; large for a short-arc NEO, and N says
    /// that too. Zero means it was never computed.
    double nonlinearity_index = 0.0;
    /// 1-sigma error ellipse in the plane of sky, semi-axes and position angle
    /// of the major axis. Includes the stellar contribution (Eq. 17).
    Angle err_major, err_minor, err_pa;
    /// Second-order bias of the shadow position (Eq. 14), cross-track. The
    /// linear theory predicts exactly zero, so this is a pure second-order
    /// term.
    physics::Distance bias_cross_track;
    /// The star's own errors were not available: the ellipse and the
    /// cross-track error are the orbit's alone.
    bool is_star_error_missing = false;
};

struct OccultationParameters : ShadowAtClosestApproach,
                               ShadowCurvature,
                               EventGeometry,
                               EventSky,
                               EventApparentStar,
                               EventBrightness,
                               EventDistances,
                               EventCircumstances,
                               EventSkyError {
    Eigen::Vector3d shadow_velocity_vector;
    physics::Velocity shadow_velocity_fundamental_plane;
};

struct BodyOccultation {
    std::string name;
    OccultationParameters params;
    physics::Distance diameter;
};

struct OccultationCandidate {
    std::string asteroid_id;
    catalog::Star star;
    OccultationParameters params;
};

struct OccultationSystemCandidate {
    catalog::Star star;
    std::vector<BodyOccultation> bodies;
};

/// The deflection models live with the other star options (star::).
using star::LightDeflectionModel;
using star::light_deflection_model_named;

/// Highest Sun of an observable event, with and without a configuration file:
/// two different values used to make the same search find different events.
inline constexpr double DEFAULT_SUN_LIMIT_DEG = -6.0;
/// The Sun never stands higher than this: the limit is removed.
inline constexpr double NO_SUN_LIMIT_DEG = 90.0;

/// Limits on the star and on the sky of an event.
struct EventVisibilityLimits {
    double max_mag_star = 14.0;
    double min_mag_drop = 0.05;
    double min_sun_altitude = DEFAULT_SUN_LIMIT_DEG;
    double min_moon_dist = 5.0;
    double min_object_altitude = 10.0;
};

/// How the star is propagated and which shadows are kept.
struct EventStarHandling {
    bool use_proper_motion = true;
    bool use_parallax = true;
    bool filter_daylight = true;
    physics::Distance max_shadow_distance = physics::Distance::from_km(10000.0);
    bool compute_uncertainty = true;
};

/// Limits on the duration and on the asteroid.
struct EventSizeLimits {
    // Advanced Scientific Filters
    double min_duration_s = 0.0;
    double min_asteroid_diameter_km = 0.0;
    double max_asteroid_diameter_km = 0.0;  // 0 = disabilitato; esclude i corpi
                                            // grandi (path lunghi, molti coni)
};

/// Observer the events are searched for.
struct EventSiteLimits {
    // Site-Specific Proximity Filters
    double obs_lat = 0.0;
    double obs_lon = 0.0;
    double max_obs_dist_km = 0.0;  // 0.0 = disabled
};

struct OccultationConfig : EventVisibilityLimits,
                           EventStarHandling,
                           EventSizeLimits,
                           EventSiteLimits {
    // Scientific Quality Filters
    double max_gaia_ruwe =
        99.0;  // Rejects targets with RUWE > limit (e.g. 1.4)
    double max_moon_phase = 1.0;  // 0.0 to 1.0 (Full)

    /// How the star is placed and judged (keys star.*).
    star::StarAnalysisOptions star_options;
};

/// Inputs of the occultation search of one asteroid against the catalog.
struct OccultationSearchRequest {
    std::string asteroid_id;
    physics::KeplerianStateTyped<core::ECLIPJ2000> initial_elements;
    time::EpochTDB start;
    time::EpochTDB end;
    OccultationConfig config;
    /// Optional: called with the progress 0..1 after each daily segment.
    /// Returning `false` cancels the search: the remaining segments are
    /// skipped and the events found so far are returned.
    std::function<bool(double)> progress;
};

/**
 * @brief Inputs of the plane-of-sky uncertainty of an event (SCOPE).
 *
 * covariance_t0 is the orbit covariance at the epoch of initial_state, in AU
 * and AU/day, ECLIPJ2000 (from AstDyS via
 * EquinoctialElements::jacobian_to_cartesian()). The frame tag of
 * initial_state is ECLIPJ2000 and it is meant literally: an older signature
 * said GCRF while being fed a heliocentric ecliptic state through cast_frame,
 * which is exactly the kind of silent relabelling the frame tags exist to
 * prevent.
 */
struct UncertaintyInputs {
    catalog::Star star;
    Eigen::Matrix<double, 6, 6> covariance_t0;
    physics::CartesianStateTyped<core::ECLIPJ2000> initial_state;
};

/// Bodies of a ChebyshevEphemerisManager searched over [start, end]. A view:
/// the referenced objects must outlive the call.
struct ManagedBodiesSearch {
    const std::vector<std::string>& ids;
    const class ChebyshevEphemerisManager& manager;
    time::EpochTDB start;
    time::EpochTDB end;
    const OccultationConfig& config;
};

/// Bodies of an SPK kernel (NAIF ids as text) searched over [start, end]. A
/// view: the referenced objects must outlive the call.
struct SpkSystemSearch {
    const std::vector<std::string>& naif_ids;
    const std::string& kernel_path;
    time::EpochTDB start;
    time::EpochTDB end;
    const OccultationConfig& config;
};

/// Occultation search and event geometry.
class OccultationLogic {
public:
    /// Every parameter of the event at t_ca that needs no orbit covariance.
    /// Without an ephemeris only the fundamental-plane quantities are filled.
    static OccultationParameters compute_parameters(
        const EventDirections& event, const time::EpochTDB& t_ca,
        std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem);

    /// Searches the occultations of one asteroid against the Gaia catalog,
    /// one daily Chebyshev segment at a time; sorted by closest approach.
    static std::vector<OccultationCandidate> find_occultations(
        const OccultationSearchRequest& request, AstDynEngine& engine);

    /// Candidates grouped by star: several bodies (e.g. the moons of a
    /// system) can occult the same star. Empty when the kernel or an id is
    /// unusable.
    static std::vector<OccultationSystemCandidate> find_system_occultations(
        const SpkSystemSearch& search, AstDynEngine& engine);

    /// Candidates of every managed body, body after body; bodies outside the
    /// diameter limits are skipped before their paths are searched.
    static std::vector<OccultationCandidate> find_multi_asteroid_occultations(
        const ManagedBodiesSearch& search, AstDynEngine& engine);

    /// SCOPE: propagates the orbit covariance to the event and projects it
    /// on the plane of sky, adding the star's own uncertainty.
    static void apply_uncertainty(OccultationParameters& params,
                                  const UncertaintyInputs& inputs,
                                  AstDynEngine& engine);
};

}  // namespace astdyn::astrometry

#endif
