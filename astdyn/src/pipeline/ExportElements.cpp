#include <Eigen/Dense>

#include "ExportConstants.hpp"
#include "ExportSections.hpp"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"

namespace astdyn::pipeline::export_sections {
namespace {

using namespace occelmnt;

/// Shadow-axis polynomial in Earth radii and hours. Occult4's polynomial is
///     x(t) = x + dx t + d2x t^2 + d3x t^3
/// so the coefficients already include the factorial.
void fill_shadow_polynomial(OccultationEvent& ev,
                            const astrometry::OccultationParameters& pr) {
    constexpr double ORA = SECONDS_PER_HOUR;
    ev.x = pr.xi_ca.to_m() / EARTH_RADIUS_M;
    ev.y = pr.eta_ca.to_m() / EARTH_RADIUS_M;
    ev.dx = pr.dxi_dt.to_ms() * SECONDS_PER_HOUR / EARTH_RADIUS_M;
    ev.dy = pr.deta_dt.to_ms() * SECONDS_PER_HOUR / EARTH_RADIUS_M;
    ev.d2x = HALF * pr.d2xi_dt2 * ORA * ORA / EARTH_RADIUS_M;
    ev.d2y = HALF * pr.d2eta_dt2 * ORA * ORA / EARTH_RADIUS_M;
    ev.d3x = pr.d3xi_dt3 * ORA * ORA * ORA /
             (THIRD_ORDER_FACTORIAL * EARTH_RADIUS_M);
    ev.d3y = pr.d3eta_dt3 * ORA * ORA * ORA /
             (THIRD_ORDER_FACTORIAL * EARTH_RADIUS_M);
}

void rotate(const Eigen::Matrix2d& to_date, double& u, double& v) {
    const Eigen::Vector2d r = to_date * Eigen::Vector2d(u, v);
    u = r.x();
    v = r.y();
}

/// Gli elementi del formato sono sull'equatore della data (vedi
/// fundamental_plane_j2000_to_date).
void rotate_to_equator_of_date(OccultationEvent& ev,
                               const EventContext& context) {
    const auto& cand = context.candidate;
    const auto& pr = cand.params;
    const double ra =
        (pr.has_apparent_star ? pr.star_ra_apparent : cand.star.ra).to_rad();
    const double dec =
        (pr.has_apparent_star ? pr.star_dec_apparent : cand.star.dec).to_rad();
    const Eigen::Matrix2d alla_data =
        coordinates::fundamental_plane_j2000_to_date(context.t_tt, ra, dec);
    rotate(alla_data, ev.x, ev.y);
    rotate(alla_data, ev.dx, ev.dy);
    rotate(alla_data, ev.d2x, ev.d2y);
    rotate(alla_data, ev.d3x, ev.d3y);
}

void fill_earth(OccultationEvent& ev,
                const astrometry::OccultationParameters& pr) {
    ev.substellar_lon_deg = pr.substar_lon.to_deg();
    ev.substellar_lat_deg = pr.substar_lat.to_deg();  // geocentric == app. Dec
    ev.subsolar_lon_deg = pr.subsolar_lon.to_deg();
    ev.subsolar_lat_deg = pr.subsolar_lat.to_deg();
    ev.jwst = false;
}

/// Occult4's "apparent of date" includes the annual aberration.
void fill_apparent_star(OccultationEvent& ev, const EventContext& context,
                        const astrometry::SkyCoord<core::GCRF>& at_event) {
    const auto& pr = context.candidate.params;
    const auto app =
        pr.has_apparent_star
            ? coordinates::apparent_place(context.t_tt, pr.star_ra_apparent,
                                          pr.star_dec_apparent)
            : coordinates::apparent_place(context.t_tt, at_event.ra(),
                                          at_event.dec());
    ev.star_app_ra_h = app.ra.to_deg() / DEG_PER_HOUR_OF_RA;
    ev.star_app_dec_deg = app.dec.to_deg();
}

/// Nessun controllo sulle stelle vicine viene eseguito. La specifica
/// occelmnt: "Set to -1 if a check for nearby stars has not occurred".
/// Zero direbbe che abbiamo cercato entro 15 arcsec senza trovare nulla.
void fill_star_flags(OccultationEvent& ev, const catalog::Star& star) {
    ev.star_diameter_mas = star.angular_diameter_mas;
    ev.double_star_code = 0;
    ev.k2_flag = "";
    ev.mag_drops_adjusted = 0;
    ev.bright_nearby_count = NOT_CHECKED;
    ev.total_nearby_count = NOT_CHECKED;
}

}  // namespace

void fill_elements(OccultationEvent& ev, const EventContext& context) {
    ev.elements_source = "AstDyn";
    ev.duration_s = context.candidate.params.max_duration.to_seconds();
    ev.year = context.year;
    ev.month = context.month;
    ev.day = context.day;
    ev.ut_closest_h = context.day_fraction * HOURS_PER_DAY;
    fill_shadow_polynomial(ev, context.candidate.params);
    rotate_to_equator_of_date(ev, context);
}

/// The star: the spec asks for the BCRS position at the epoch of the event
/// with NO parallax applied, which is exactly what predict_at() returns when
/// it is called without an observer position. Identificativo posizionale:
/// Occult4 non conosce i source_id di Gaia, che resta nel JSON nativo.
void fill_earth_and_star(OccultationEvent& ev, const EventContext& context) {
    const auto& cand = context.candidate;
    fill_earth(ev, cand.params);
    const auto s_ep = cand.star.predict_at(cand.params.t_ca);
    ev.star_ra_h = s_ep.ra().to_deg() / DEG_PER_HOUR_OF_RA;
    ev.star_dec_deg = s_ep.dec().to_deg();
    ev.star_id = positional_star_designation(ev.star_ra_h, ev.star_dec_deg);
    ev.gaia_source_id = std::to_string(cand.star.source_id);
    assign_star_magnitudes(cand.star, ev);
    fill_star_flags(ev, cand.star);
    fill_apparent_star(ev, context, s_ep);
}

}  // namespace astdyn::pipeline::export_sections
