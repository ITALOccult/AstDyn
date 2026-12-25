#include <chrono>
#include <cmath>
#include <cstdio>

#include "ExportConstants.hpp"
#include "ExportSections.hpp"
#include "astdyn/astrometry/StarDiameter.hpp"
#include "astdyn/star/StarQuality.hpp"

namespace astdyn::pipeline::export_sections {
namespace {

using namespace occelmnt;

/// HG apparent magnitude. Occult4 writes -5.00 when it cannot compute one;
/// zero would claim an object brighter than Vega and poison the magnitude
/// drop, so the sentinel is honoured rather than reinvented. V and R of the
/// asteroid as Occult4 writes them without colour data: R = V - 0.45
/// (MinorPlanetOccultationElements.cs). Its reader double.Parse's these
/// fields: left empty, as we used to write them, they fail the whole file.
void fill_object_magnitudes(OccultationEvent& ev,
                            const astrometry::OccultationParameters& pr,
                            const AsteroidPhysics& body) {
    ev.object_mag = astrometry::hg_magnitude(
        {body.h_mag, body.g_slope},
        {pr.heliocentric_distance.to_au(), pr.geocentric_distance.to_au()},
        pr.phase_angle);
    ev.mag_v_asteroid = ev.object_mag;
    ev.mag_r_asteroid = ev.object_mag - ASTEROID_V_MINUS_R;
    assign_magnitude_drops(ev);
}

/// <Orbit>: low-precision, for plotting only.
void fill_orbit(OccultationEvent& ev, const KeplerianElements& el,
                const AsteroidPhysics& body) {
    auto [oy, om, od, ofrac] = time::mjd_to_calendar(el.epoch.mjd());
    ev.equinox = 0.0;  // J2000
    ev.mean_anomaly_deg = el.M.to_deg();
    ev.epoch_year = oy;
    ev.epoch_month = om;
    ev.epoch_day = od;
    ev.peri_deg = el.omega.to_deg();
    ev.node_deg = el.node.to_deg();
    ev.inclination_deg = el.i.to_deg();
    ev.eccentricity = el.e;
    ev.semi_major_axis_au = el.a.to_au();
    ev.perihelion_au = el.a.to_au() * (1.0 - el.e);
    ev.h0 = body.h_mag;
    ev.coeff_log_r = COEFF_LOG_R;  // standard for asteroids
    ev.g_param = body.g_slope;
}

/// La specifica prescrive -1 per "non impostato". Scrivere 0 significa
/// affermare di aver eseguito un controllo che non facciamo: per il RUWE
/// vuol dire un valore nullo, impossibile (una stella singola ben misurata
/// ha RUWE ~1). Il moto proprio viene sempre da Gaia DR3, mai da UCAC4.
/// duplicate_source is Gaia's duplicated_source when the star file gives
/// it; the quality verdict goes in the JSON (star.quality).
void fill_reliability(OccultationEvent& ev, const catalog::Star& star) {
    ev.reliability = (star.ruwe > 0.0) ? star.ruwe : NOT_SET;
    const auto duplicated = star.details.multiplicity.duplicated_source;
    ev.duplicate_source = duplicated ? int{*duplicated} : NOT_CHECKED;
    const auto quality = star::star_quality(star);
    ev.star_quality = star::name_of(quality.verdict);
    ev.star_quality_reasons = quality.reasons;
    ev.non_gaia_pm = 0;
    ev.pm_added_from_ucac4 = 0;
}

/// This field is the date the prediction was COMPUTED, not the event epoch;
/// the latter lives in <Elements>.
double prediction_date_mjd(std::chrono::system_clock::time_point computed) {
    const double unix_s =
        std::chrono::duration<double>(computed.time_since_epoch()).count();
    return MJD_OF_UNIX_EPOCH + unix_s / SECONDS_PER_DAY;
}

/// Occult4's convention: the diameter field is the shadow width, the
/// asteroid widened by the star (StarDiameter.hpp).
void fill_size_and_distance(OccultationEvent& ev, const EventContext& context,
                            const AsteroidPhysics& body) {
    ev.distance_au = context.candidate.params.geocentric_distance.to_au();
    ev.diameter_km = astrometry::shadow_width_km(
        body.diameter_km, context.candidate.star.angular_diameter_mas,
        ev.distance_au);
    ev.diameter_uncertainty_km = body.diameter_sigma_km;
}

}  // namespace

void fill_object(OccultationEvent& ev, const EventContext& context,
                 const KeplerianElements& elements,
                 const AsteroidPhysics& body) {
    const auto& pr = context.candidate.params;
    const std::string& ast_id = context.candidate.asteroid_id;
    ev.object_number = ast_id;
    ev.object_name = body.name.empty() ? ast_id : body.name;
    fill_object_magnitudes(ev, pr, body);
    fill_size_and_distance(ev, context, body);
    ev.n_rings = 0;
    ev.n_moons = 0;
    // The format wants dRA in SECONDS OF TIME per hour; our rate is dRA (not
    // dRA*cos(dec)) in arcsec per hour, so only the 15 is needed.
    ev.d_ra_s_hr = pr.d_ra_arcsec_hr / DEG_PER_HOUR_OF_RA;
    ev.d_dec_as_hr = pr.d_dec_arcsec_hr;
    ev.taxonomy = "";
    ev.moon_in_planet_shadow = 0;
    fill_orbit(ev, elements, body);
}

/// <Errors>, where SCOPE surfaces. Meaningful only when a covariance was
/// supplied and apply_uncertainty ran: an ellipse of zero means "not
/// computed", not "certain", and the error basis says which.
///
/// Occult4's field 5 is the quadrature sum of the two semi-axes: its 0.0790
/// is sqrt(0.0690^2 + 0.0387^2) = 0.0791. The path uncertainty, in path
/// widths, uses only the CROSS-TRACK component, which is what displaces the
/// path. Reconstructing Occult4's own numbers gives 59.1 against the 59.015
/// of its prediction page, while its <Errors> record carries 60.015 --
/// exactly one more; the specification does not explain the offset, so the
/// physical quantity is written and the discrepancy left visible.
///
/// "Known errors" richiede covarianze misurate per stella E asteroide; noi
/// abbiamo quella dell'asteroide e l'incertezza dell'effemeride: Star+PEU.
/// L'indice di nonlinearita' e' una quantita' SCOPE: va nel JSON nativo, in
/// un campo proprio, non nella stringa della sorgente.
void fill_errors(OccultationEvent& ev, const EventContext& context,
                 double shadow_width_km) {
    const auto& pr = context.candidate.params;
    const bool have_cov = pr.err_major.to_rad() > 0.0;
    ev.err_major_as = pr.err_major.to_arcsec();
    ev.err_minor_as = pr.err_minor.to_arcsec();
    ev.err_pa_deg = pr.err_pa.to_deg();
    ev.err_1sigma_as = std::hypot(ev.err_major_as, ev.err_minor_as);
    const double cross_track_km = pr.cross_track_uncertainty.to_km();
    ev.err_path_widths = (have_cov && shadow_width_km > 0.0)
                             ? cross_track_km / shadow_width_km
                             : 0.0;
    ev.error_basis = have_cov ? "Star+PEU" : "Star+Assumed";
    fill_reliability(ev, context.candidate.star);
    if (have_cov && pr.nonlinearity_index > 0.0) {
        ev.nonlinearity_index = pr.nonlinearity_index;
    }
}

/// Format: yyyymmdd_xxxxxx -- the event date plus the tail of the star id.
/// La coda va presa dall'identificativo che SCRIVIAMO, non dal source_id di
/// Gaia: e' cosi' che OccultWatcher riconosce due predizioni come riferite
/// allo stesso evento (J175336.90-214720.9 -> 4720.9).
void fill_identity(OccultationEvent& ev, const EventContext& context) {
    char buf[TEXT_BUFFER_SIZE];
    std::snprintf(buf, sizeof(buf), "%04d%02d%02d", context.year, context.month,
                  context.day);
    const std::string& sid = ev.star_id;
    const auto tail_length = static_cast<std::size_t>(STAR_ID_TAIL_LENGTH);
    ev.event_id =
        std::string(buf) + "_" +
        (sid.size() > tail_length ? sid.substr(sid.size() - tail_length) : sid);
    ev.prediction_mjd = prediction_date_mjd(std::chrono::system_clock::now());
}

}  // namespace astdyn::pipeline::export_sections
