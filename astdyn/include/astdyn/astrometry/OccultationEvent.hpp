/**
 * @file OccultationEvent.hpp
 * @brief One occultation event in Occult4's "occelmnt" XML format.
 *
 * Field names and order follow Occult4's published specification. The previous
 * version of this struct was written by inferring the layout from sample files,
 * and several fields were mis-assigned: the sub-solar point was stored as an
 * altitude and a duration, the mean anomaly and the argument of perihelion were
 * swapped, and the proper motions occupied the slots reserved for the stellar
 * diameter and the double-star code. Keeping the names aligned with the
 * specification is what makes such drift visible.
 *
 *   <Elements> source, duration, year, month, day, UT at closest,
 *              x, y, dX, dY, d2X, d2Y, d3X, d3Y
 *   <Earth>    SubstellarLong, SubstellarLat, SubsolarLong, SubsolarLat, JWST
 *   <Star>     Identifier, RA, Dec, Mb, Mv, Mr, dia, double star code, K2 flag,
 *              Apparent RA, Apparent Dec, MdropV, MdropR,
 *              MagDropsAdjusted, BrightNearbyCount, TotalNearbyCount
 *   <Object>   number, name, magnitude, diameter, distance, #rings, #moons,
 *              dRA, dDec, Taxonomy, DiameterUncertainty,
 *              PlanetMoonInPlanetShadow, MagV, MagR
 *   <Orbit>    equinox, MA, yr, month, day, peri, node, i, e, a, q,
 *              H0, Coeff LogR, G
 *   <Errors>   in Pathwidths, major axis, minor axis, PA, 1 sigma,
 *              Error basis, Reliability, Duplicate, Non-GAIA pm, pm from UCAC4
 *   <ID>       ID, MJD of the prediction calculation
 */

#ifndef ASTDYN_ASTROMETRY_OCCULTATION_EVENT_HPP
#define ASTDYN_ASTROMETRY_OCCULTATION_EVENT_HPP

#include "astdyn/shape/ShapeReport.hpp"

#include <optional>
#include <string>
#include <vector>

namespace astdyn::astrometry {

/// What the fit of the orbit used and left.
struct OrbitFitOutcome {
    std::string source;              ///< AstDyn, ITALOccult, JPL, ...
    bool is_fit_requested = false;   ///< diffcorr.enabled with observations
    bool is_fitted = false;          ///< the fit replaced the given orbit
    bool has_gaia_fpr = false;       ///< the fit used Gaia FPR observations
    int observation_count = 0;       ///< observations of the fit
    int rejected_count = 0;          ///< of which set aside as outliers
    double rms_arcsec = 0.0;         ///< RMS of the fit residuals
};

/// A single occultation event, mapped one-to-one onto the occelmnt format.
/// The orbit a prediction used and what the orbit fit did with it (JSON
/// "orbit_used"; the XML is unchanged).
struct OrbitUsed : OrbitFitOutcome {
    std::string fit_failure;         ///< why the fit was not used, or empty
    /// Diameter [km] that put the Gaia places at the photocentre; 0: none.
    double gaia_photocentre_diameter_km = 0.0;
    /// The photocentre was wanted and no diameter is measured: no shift.
    bool is_gaia_diameter_missing = false;
};

/// <Elements>: source of the elements, duration and time.
struct EventTime {
    // ---- <Elements> : Besselian elements ----------------------------------
    std::string elements_source;  ///< Orbit source + prediction date.
    double duration_s = 0.0;      ///< Maximum duration [s].
    int year = 0, month = 0, day = 0;
    double ut_closest_h =
        0.0;  ///< UT of closest approach to the geocentre [h].
};

/// <Elements>: shadow axis and its first two derivatives.
struct EventBesselian {
    double x = 0.0,
           y = 0.0;  ///< Shadow axis at closest approach [Earth radii].
    double dx = 0.0, dy = 0.0;    ///< Rate of change [Earth radii/hour].
    double d2x = 0.0, d2y = 0.0;  ///< 2nd-order rate.
};

/// <Elements>: third order and nonlinearity.
struct EventThirdOrder {
    double d3x = 0.0, d3y = 0.0;  ///< 3rd-order rate.

    /// Indice di nonlinearita' SCOPE: quanto la mappa dalla covarianza
    /// cartesiana al piano del cielo si discosta dall'approssimazione lineare.
    /// Non fa parte del formato occelmnt, compare solo nel JSON nativo.
    double nonlinearity_index = 0.0;
};

/// <Earth>: sub-star and sub-solar points.
struct EventEarth {
    // ---- <Earth> ----------------------------------------------------------
    /// Sub-star point [deg]. The latitude is "of date", i.e. geocentric, and so
    /// equals the star's apparent declination.
    double substellar_lon_deg = 0.0;
    double substellar_lat_deg = 0.0;
    /// Sub-solar point [deg]; this is what lets the terminator be drawn.
    double subsolar_lon_deg = 0.0;
    double subsolar_lat_deg = 0.0;
    bool jwst = false;  ///< Prediction is for the JWST location.
};

/// <Star>: name and BCRS position.
struct EventStarPlace {
    // ---- <Star> -----------------------------------------------------------
    std::string star_id;
    /// Gaia DR3 source_id: not part of occelmnt, written only to the native
    /// JSON.
    std::string gaia_source_id;
    /// BCRS: ICRS frame, epoch of the event (proper motion applied), no
    /// parallax.
    double star_ra_h = 0.0;
    double star_dec_deg = 0.0;
};

/// <Star>: brightness, size and kind.
struct EventStarLight {
    double mag_b = 99.0, mag_v = 99.0, mag_r = 99.0;
    double star_diameter_mas = 0.0;
    int double_star_code =
        0;                ///< 0 none, 1 WDS, 2 other, 4 variable; cumulative.
    std::string k2_flag;  ///< "K" for a Kepler-2 target.
    /// For want of colours V is Gaia's G, and the drop approximate (JSON).
    bool is_mag_v_from_g = false;
};

/// <Star>: apparent place, magnitude drops and neighbours.
struct EventStarSurroundings {
    double star_app_ra_h = 0.0;  ///< Apparent position, of date.
    double star_app_dec_deg = 0.0;
    double mag_drop_v = 0.0, mag_drop_r = 0.0;
    int mag_drops_adjusted = 0;
    int bright_nearby_count = -1;  ///< -1 when no check was performed.
    int total_nearby_count = -1;
};

/// <Object>: name, brightness, size and distance.
struct EventObject {
    // ---- <Object> ---------------------------------------------------------
    std::string object_number;  ///< Asteroid number, or PxMyy for a moon.
    std::string object_name;
    double object_mag = 0.0;   ///< Apparent magnitude.
    double diameter_km = 0.0;  ///< Augmented by the star's diameter.
    double distance_au = 0.0;  ///< Geocentric distance.
    int n_rings = 0, n_moons = 0;
};

/// <Object>: motion, taxonomy and uncertainty.
struct EventObjectDetails {
    double d_ra_s_hr = 0.0;    ///< Hourly change in RA [s of time/hour].
    double d_dec_as_hr = 0.0;  ///< Hourly change in Dec [arcsec/hour].
    std::string taxonomy;
    double diameter_uncertainty_km = 0.0;
    int moon_in_planet_shadow = 0;
    double mag_v_asteroid = 0.0, mag_r_asteroid = 0.0;
};

/// <Orbit>: epoch and mean anomaly.
struct EventOrbitPlace {
    // ---- <Orbit> : low-precision, for plotting only -----------------------
    double equinox = 0.0;
    double mean_anomaly_deg = 0.0;
    int epoch_year = 0, epoch_month = 0, epoch_day = 0;
};

/// <Orbit>: orientation and size.
struct EventOrbitShape {
    double peri_deg = 0.0;
    double node_deg = 0.0;
    double inclination_deg = 0.0;
    double eccentricity = 0.0;
    double semi_major_axis_au = 0.0;
    double perihelion_au = 0.0;
};

/// <Orbit>: magnitude law.
struct EventOrbitMagnitude {
    double h0 = 0.0;
    double coeff_log_r = 0.0;
    double g_param = 0.15;
};

/// <Errors>: error of the path.
struct EventErrors {
    // ---- <Errors> ---------------------------------------------------------
    double err_path_widths = 0.0;  ///< Path location error, in path widths.
    double err_major_as = 0.0, err_minor_as = 0.0, err_pa_deg = 0.0;
    double err_1sigma_as = 0.0;
    std::string error_basis;    ///< "Known errors", "Star+PEU", ...
};

/// <Errors>: checks on the star.
struct EventStarChecks {
    double reliability = -1.0;  ///< Usually the RUWE; -1 when not set.
    int duplicate_source = -1;
    int non_gaia_pm = -1;
    int pm_added_from_ucac4 = -1;
};

struct OccultationEvent : EventTime,
                          EventBesselian,
                          EventThirdOrder,
                          EventEarth,
                          EventStarPlace,
                          EventStarLight,
                          EventStarSurroundings,
                          EventObject,
                          EventObjectDetails,
                          EventOrbitPlace,
                          EventOrbitShape,
                          EventOrbitMagnitude,
                          EventErrors,
                          EventStarChecks {
    // ---- JSON star.quality : AstDyn's verdict on the star (star::StarQuality)
    /// Warnings of the prediction, in the JSON only: gaia_fpr_missing,
    /// star_errors_missing, star_colours_missing.
    std::vector<std::string> warnings;
    std::optional<OrbitUsed> orbit_used;  ///< set by ioccultcalc
    /// Shadow of the DAMIT shapes, when asked for (JSON "shape").
    std::optional<shape::ShapeReport> shape_report;
    std::string star_quality;  ///< good, caution or unreliable
    std::vector<std::string> star_quality_reasons;

    // ---- <ID> -------------------------------------------------------------
    std::string event_id;  ///< yyyymmdd_xxxxxx
    /// MJD of the prediction calculation -- NOT the epoch of the event, which
    /// lives in <Elements>.
    double prediction_mjd = 0.0;
};

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_OCCULTATION_EVENT_HPP
