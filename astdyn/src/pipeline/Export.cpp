#include "astdyn/pipeline/Export.hpp"

#include "astdyn/catalog/GaiaDR3Catalog.hpp"
#include "astdyn/catalog/GaiaToJohnson.hpp"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/io/OccultationJSONIO.hpp"
#include "astdyn/io/OccultationXMLIO.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>

namespace astdyn::pipeline {

using namespace astdyn::astrometry;

namespace {

/// Usable magnitude? Zero is what never-filled catalogue fields hold.
bool magnitudine_disponibile(double m) {
    // Lo ZERO va escluso esplicitamente: e' il valore che restano i campi mai
    // popolati (GaiaStar non li inizializza e il lettore SQLite non li scrive,
    // perche' il catalogo ha la sola banda G). Escluderlo costa la possibilita'
    // di rappresentare una stella di magnitudine esattamente 0.00 — Vega ne ha
    // 0.03 — ma quel caso non si distingue comunque da un campo vuoto.
    if (m == 0.0) return false;
    return m > -2.0 && m < 30.0;
}

/// A directory that cannot be created is not an exception here: the writer that
/// follows fails to open the file and returns false, the outcome callers check.
void create_parent_directory(const std::string& path) {
    const auto parent = std::filesystem::path(path).parent_path();
    std::error_code ignored;
    if (!parent.empty()) std::filesystem::create_directories(parent, ignored);
}

}  // namespace

/// Denominazione posizionale Jhhmmss.ss+ddmmss.s a partire dalle coordinate.
///
/// Occult4 non memorizza il source_id di Gaia — il suo record e' di 42 byte e
/// contiene solo posizione, moti propri, magnitudini e incertezze — quindi
/// identifica le stelle per posizione. Un identificativo "Gaia DR3 <numero>"
/// non viene riconosciuto, e i suoi spazi rompono gli indirizzi che
/// OccultWatcher costruisce concatenandolo.
std::string positional_star_designation(double ra_ore, double dec_gradi) {
    // RA in ore, minuti, secondi con due decimali
    double r = ra_ore;
    if (r < 0.0) r += 24.0;
    int rh = static_cast<int>(r);
    double rm_f = (r - rh) * 60.0;
    int rm = static_cast<int>(rm_f);
    double rs = (rm_f - rm) * 60.0;
    // il centesimo di secondo puo' arrotondare a 60: si riporta
    if (rs >= 59.995) {
        rs = 0.0;
        if (++rm == 60) {
            rm = 0;
            if (++rh == 24) rh = 0;
        }
    }

    // Dec in gradi, primi, secondi con un decimale
    const char segno = (dec_gradi < 0.0) ? '-' : '+';
    double d = std::abs(dec_gradi);
    int dd = static_cast<int>(d);
    double dm_f = (d - dd) * 60.0;
    int dm = static_cast<int>(dm_f);
    double ds = (dm_f - dm) * 60.0;
    if (ds >= 59.95) {
        ds = 0.0;
        if (++dm == 60) {
            dm = 0;
            ++dd;
        }
    }

    // Convenzione verificata sul riferimento J175336.90-214720.9, ottenuto da
    // RA 17.89358196 h (36.895056 s) e Dec -21.78915475 deg (20.957100 arcsec):
    // l'ascensione retta ARROTONDA, la declinazione TRONCA verso lo zero.
    // Troncare la declinazione evita che un raffinamento di un centesimo di
    // arcsec faccia slittare il primo e cambi il nome della stella.
    ds = std::floor(ds * 10.0) / 10.0;

    char buf[32];
    std::snprintf(buf, sizeof(buf), "J%02d%02d%05.2f%c%02d%02d%04.1f", rh, rm,
                  rs, segno, dd, dm, ds);
    return buf;
}

/// Valore che Occult4 usa per una magnitudine non nota.
constexpr double kMagAssente = 99.0;

/// G, BP e RP della stella: dal catalogo se le ha, altrimenti dall'archivio
/// Gaia (il nostro estratto SQLite porta solo la G).
static bool ha_colore(const catalog::StarPhotometry& fotometria) {
    return magnitudine_disponibile(fotometria.bp_mag) &&
           magnitudine_disponibile(fotometria.rp_mag);
}

static catalog::StarPhotometry fotometria_gaia(const catalog::Star& stella) {
    catalog::StarPhotometry fotometria{stella.g_mag, stella.bp_mag,
                                       stella.rp_mag};
    if (ha_colore(fotometria)) return fotometria;
    if (auto da_archivio = catalog::GaiaDR3Catalog::instance().fetch_photometry(
            stella.source_id))
        fotometria = *da_archivio;
    // Anche una lista --star senza BP/RP restituisce una fotometria (solo G):
    // l'avviso va dato su quello che manca, non su come lo si e' cercato.
    if (!ha_colore(fotometria) && io::is_offline_mode())
        std::cerr << "[stelle] off-line: Gaia DR3 " << stella.source_id
                  << " senza BP/RP locali, V = G (nessun colore)\n";
    return fotometria;
}

/// Occult4 vuole V e R di Johnson-Cousins, non G/BP/RP: senza colore la G resta
/// il surrogato di V. La B si lascia assente: lo scrittore la ricava da V e R
/// con la relazione di Occult4, come fa Occult4 stesso per le stelle Gaia.
static void assegna_magnitudini_johnson(const catalog::Star& stella,
                                        OccultationEvent& ev) {
    const auto fotometria = fotometria_gaia(stella);
    ev.mag_b = kMagAssente;
    ev.mag_v = magnitudine_disponibile(fotometria.g_mag) ? fotometria.g_mag
                                                         : kMagAssente;
    ev.mag_r = kMagAssente;
    if (!magnitudine_disponibile(fotometria.g_mag) ||
        !magnitudine_disponibile(fotometria.bp_mag) ||
        !magnitudine_disponibile(fotometria.rp_mag))
        return;
    const double bp_rp_mag = fotometria.bp_mag - fotometria.rp_mag;
    if (auto v = catalog::johnson_v_from_gaia(fotometria.g_mag, bp_rp_mag))
        ev.mag_v = *v;
    if (auto r = catalog::cousins_r_from_gaia(fotometria.g_mag, bp_rp_mag))
        ev.mag_r = *r;
}

OccultationEvent to_occult_event(const Candidate& cand,
                                 const KeplerianElements& el,
                                 const AsteroidPhysics& physics) {
    AsteroidPhysics body = physics;
    if (body.name.empty()) body.name = catalog_asteroid_name(cand.asteroid_id);
    const std::string& ast_id = cand.asteroid_id;
    const double diameter_km = body.diameter_km;
    const double h_mag = body.h_mag;
    const double g_slope = body.g_slope;
    const std::string& ast_name = body.name;
    constexpr double kEarthRadiusM = 6378137.0;
    const auto& pr = cand.params;
    OccultationEvent ev;

    const time::EpochUTC t_utc = time::to_utc(pr.t_ca);
    const time::EpochTT t_tt = time::to_tt(t_utc);
    auto [ey, em, ed, efrac] = time::mjd_to_calendar(t_utc.mjd());

    // ---- <Elements> : the payload Occult4 uses to draw the path -----------
    ev.elements_source = "AstDyn";
    ev.duration_s = pr.max_duration.to_seconds();
    ev.year = ey;
    ev.month = em;
    ev.day = ed;
    ev.ut_closest_h = efrac * 24.0;
    ev.x = pr.xi_ca.to_m() / kEarthRadiusM;
    ev.y = pr.eta_ca.to_m() / kEarthRadiusM;
    ev.dx = pr.dxi_dt.to_ms() * 3600.0 / kEarthRadiusM;
    ev.dy = pr.deta_dt.to_ms() * 3600.0 / kEarthRadiusM;
    // Termini di ordine superiore, nelle unita' del formato: raggi terrestri
    // per ora elevata alla potenza corrispondente. Il polinomio di Occult4 e'
    //     x(t) = x + dx t + d2x t^2 + d3x t^3
    // quindi i coefficienti includono gia' il fattoriale.
    constexpr double ORA = 3600.0;
    ev.d2x = 0.5 * pr.d2xi_dt2 * ORA * ORA / kEarthRadiusM;
    ev.d2y = 0.5 * pr.d2eta_dt2 * ORA * ORA / kEarthRadiusM;
    ev.d3x = pr.d3xi_dt3 * ORA * ORA * ORA / (6.0 * kEarthRadiusM);
    ev.d3y = pr.d3eta_dt3 * ORA * ORA * ORA / (6.0 * kEarthRadiusM);

    // Gli elementi del formato sono sull'equatore della data (vedi
    // fundamental_plane_j2000_to_date).
    {
        const double ra =
            (pr.has_apparent_star ? pr.star_ra_apparent : cand.star.ra)
                .to_rad();
        const double dec =
            (pr.has_apparent_star ? pr.star_dec_apparent : cand.star.dec)
                .to_rad();
        const Eigen::Matrix2d alla_data =
            coordinates::fundamental_plane_j2000_to_date(t_tt, ra, dec);
        auto ruota = [&alla_data](double& u, double& v) {
            const Eigen::Vector2d r = alla_data * Eigen::Vector2d(u, v);
            u = r.x();
            v = r.y();
        };
        ruota(ev.x, ev.y);
        ruota(ev.dx, ev.dy);
        ruota(ev.d2x, ev.d2y);
        ruota(ev.d3x, ev.d3y);
    }

    // ---- <Earth> ----------------------------------------------------------
    ev.substellar_lon_deg = pr.substar_lon.to_deg();
    ev.substellar_lat_deg =
        pr.substar_lat.to_deg();  // geocentric == apparent Dec
    ev.subsolar_lon_deg = pr.subsolar_lon.to_deg();
    ev.subsolar_lat_deg = pr.subsolar_lat.to_deg();
    ev.jwst = false;

    // ---- <Star> -----------------------------------------------------------
    // The spec asks for the BCRS position at the epoch of the event with NO
    // parallax applied, which is exactly what predict_at() returns when it is
    // called without an observer position.
    const auto s_ep = cand.star.predict_at(pr.t_ca);
    ev.star_ra_h = s_ep.ra().to_deg() / 15.0;
    ev.star_dec_deg = s_ep.dec().to_deg();
    // Identificativo posizionale: Occult4 non conosce i source_id di Gaia.
    // Il source_id resta nel JSON nativo, dove non crea problemi.
    ev.star_id = positional_star_designation(ev.star_ra_h, ev.star_dec_deg);
    ev.gaia_source_id = std::to_string(cand.star.source_id);
    assegna_magnitudini_johnson(cand.star, ev);
    ev.star_diameter_mas = 0.0;  // not modelled
    ev.double_star_code = 0;
    ev.k2_flag = "";
    {
        Angle ra_app, dec_app;
        // Occult4's "apparent of date" includes the annual aberration.
        if (pr.has_apparent_star)
            coordinates::apparent_place(t_tt, pr.star_ra_apparent,
                                        pr.star_dec_apparent, ra_app, dec_app);
        else
            coordinates::apparent_place(t_tt, s_ep.ra(), s_ep.dec(), ra_app,
                                        dec_app);
        ev.star_app_ra_h = ra_app.to_deg() / 15.0;
        ev.star_app_dec_deg = dec_app.to_deg();
    }
    ev.mag_drops_adjusted = 0;
    // Nessun controllo sulle stelle vicine viene eseguito. La specifica
    // occelmnt: "Set to -1 if a check for nearby stars has not occurred".
    // Zero direbbe che abbiamo cercato entro 15 arcsec senza trovare nulla.
    ev.bright_nearby_count = -1;
    ev.total_nearby_count = -1;

    // ---- <Object> ---------------------------------------------------------
    ev.object_number = ast_id;
    ev.object_name = ast_name.empty() ? ast_id : ast_name;
    // HG apparent magnitude. Occult4 writes -5.00 when it cannot compute one;
    // zero would claim an object brighter than Vega and poison the magnitude
    // drop below, so the sentinel is honoured rather than reinvented.
    ev.object_mag = hg_magnitude(
        {h_mag, g_slope},
        {pr.heliocentric_distance.to_au(), pr.geocentric_distance.to_au()},
        pr.phase_angle);

    // Magnitudini dell'asteroide in V e R come le scrive Occult4 quando non ha
    // dati di colore: V e' la magnitudine dell'asteroide, R = V - 0.45
    // (MinorPlanetOccultationElements.cs). Il suo lettore fa double.Parse di
    // questi campi: vuoti, come li scrivevamo, fanno fallire il file intero.
    constexpr double kAsteroidVMinusR = 0.45;
    ev.mag_v_asteroid = ev.object_mag;
    ev.mag_r_asteroid = ev.object_mag - kAsteroidVMinusR;

    // Calo di magnitudine: durante l'evento si vede il solo asteroide, prima la
    // luce combinata. Ogni banda si calcola solo se la magnitudine stellare
    // corrispondente c'e' (anche ricavata, con la relazione di Occult4
    // R = 1.54 V - 0.54 B): con mag_r assente il calcolo dava 21.11.
    const auto calo = [](double stella, double asteroide) {
        const double combinata =
            -2.5 * std::log10(std::pow(10.0, -0.4 * stella) +
                              std::pow(10.0, -0.4 * asteroide));
        return asteroide - combinata;
    };
    double mag_r_stella = ev.mag_r;
    if (!magnitudine_disponibile(mag_r_stella) &&
        magnitudine_disponibile(ev.mag_b) &&
        magnitudine_disponibile(ev.mag_v)) {
        mag_r_stella = 1.54 * ev.mag_v - 0.54 * ev.mag_b;
    }
    if (ev.object_mag > -5.0) {
        if (magnitudine_disponibile(ev.mag_v))
            ev.mag_drop_v = calo(ev.mag_v, ev.mag_v_asteroid);
        if (magnitudine_disponibile(mag_r_stella))
            ev.mag_drop_r = calo(mag_r_stella, ev.mag_r_asteroid);
    }
    ev.diameter_km = diameter_km;
    ev.distance_au = pr.geocentric_distance.to_au();
    ev.n_rings = 0;
    ev.n_moons = 0;
    // The format wants dRA in SECONDS OF TIME per hour; our rate is dRA (not
    // dRA*cos(dec)) in arcsec per hour, so only the 15 is needed.
    ev.d_ra_s_hr = pr.d_ra_arcsec_hr / 15.0;
    ev.d_dec_as_hr = pr.d_dec_arcsec_hr;
    ev.taxonomy = "";
    ev.diameter_uncertainty_km = body.diameter_sigma_km;
    ev.moon_in_planet_shadow = 0;

    // ---- <Orbit> : low-precision, for plotting only -----------------------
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
    ev.h0 = h_mag;
    ev.coeff_log_r = 5.0;  // standard for asteroids
    ev.g_param = g_slope;

    // ---- <Errors> : this is where SCOPE surfaces --------------------------
    // These fields are only meaningful when a covariance was supplied and
    // apply_uncertainty ran; an ellipse of zero means "not computed", not
    // "certain", and the error basis says which.
    const bool have_cov = pr.err_major.to_rad() > 0.0;

    ev.err_major_as = pr.err_major.to_arcsec();
    ev.err_minor_as = pr.err_minor.to_arcsec();
    ev.err_pa_deg = pr.err_pa.to_deg();
    // Occult4's field 5 is the quadrature sum of the two semi-axes: its
    // 0.0790 is sqrt(0.0690^2 + 0.0387^2) = 0.0791.
    ev.err_1sigma_as = std::hypot(ev.err_major_as, ev.err_minor_as);

    // Path location uncertainty as a fraction of the path width. Only the
    // CROSS-TRACK component displaces the path, which is why apply_uncertainty
    // projects the ellipse onto the direction perpendicular to the motion.
    //
    // NOTE: reconstructing Occult4's own numbers gives 59.1 against the 59.015
    // shown on its prediction page, but its <Errors> record carries 60.015 --
    // exactly one more. The specification does not explain the offset, so the
    // physical quantity is written here and the discrepancy left visible rather
    // than papered over with a fudge.
    ev.err_path_widths = (have_cov && diameter_km > 0.0)
                             ? pr.cross_track_uncertainty.to_km() / diameter_km
                             : 0.0;

    // Stringhe canoniche della specifica occelmnt: Star+Assumed, Star+PEU,
    // Known errors, Assumed. "Known errors" richiede covarianze misurate per
    // ENTRAMBI, stella e asteroide; noi abbiamo quella dell'asteroide e
    // l'incertezza di picco dell'effemeride, quindi Star+PEU.
    ev.error_basis = have_cov ? "Star+PEU" : "Star+Assumed";

    // La specifica prescrive -1 per "non impostato". Scrivere 0 significa
    // affermare di aver eseguito un controllo che non facciamo: per i conteggi
    // di stelle vicine 0 vuol dire "cercate, nessuna trovata", e per il RUWE
    // vuol dire un valore nullo, impossibile (una stella singola ben misurata
    // ha RUWE ~1).
    ev.reliability = (cand.star.ruwe > 0.0) ? cand.star.ruwe : -1.0;
    ev.duplicate_source = -1;
    // Il moto proprio viene sempre da Gaia DR3 e mai da UCAC4: lo sappiamo.
    ev.non_gaia_pm = 0;
    ev.pm_added_from_ucac4 = 0;

    // L'indice di nonlinearita' e' una quantita' SCOPE, non del formato
    // occelmnt: viene riportato nel JSON nativo, in un campo proprio. Metterlo
    // nella stringa della sorgente la rendeva diversa a ogni evento, impedendo
    // a chi legge il file di riconoscere le predizioni come provenienti dalla
    // stessa origine.
    if (have_cov && pr.nonlinearity_index > 0.0) {
        ev.nonlinearity_index = pr.nonlinearity_index;
    }

    // ---- <ID> -------------------------------------------------------------
    // Format: yyyymmdd_xxxxxx -- the event date plus the tail of the star id.
    {
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%04d%02d%02d", ey, em, ed);
        // La coda va presa dall'identificativo che SCRIVIAMO, non dal source_id
        // di Gaia: e' cosi' che OccultWatcher riconosce due predizioni come
        // riferite allo stesso evento. Con J175336.90-214720.9 la coda e'
        // 4720.9, che coincide con quella delle predizioni di riferimento.
        const std::string& sid = ev.star_id;
        ev.event_id = std::string(buf) + "_" +
                      (sid.size() > 6 ? sid.substr(sid.size() - 6) : sid);
    }
    // This field is the date the prediction was COMPUTED, not the event epoch;
    // the latter lives in <Elements>.
    {
        const auto now = std::chrono::system_clock::now().time_since_epoch();
        const double unix_s = std::chrono::duration<double>(now).count();
        ev.prediction_mjd = 40587.0 + unix_s / 86400.0;  // MJD at 1970-01-01
    }

    return ev;
}

bool write_occelmnt_xml(const std::vector<OccultationEvent>& events,
                        const std::string& path) {
    create_parent_directory(path);
    return io::OccultationXMLIO::write_file(events, path);
}

std::size_t prefetch_star_photometry(const std::vector<Candidate>& candidates) {
    std::vector<int64_t> source_ids;
    for (const auto& candidate : candidates)
        source_ids.push_back(candidate.star.source_id);
    return catalog::GaiaDR3Catalog::instance().prefetch_photometry(source_ids);
}

bool write_events_json(const std::vector<OccultationEvent>& events,
                       const std::string& path) {
    create_parent_directory(path);
    return io::OccultationJSONIO::write_file(events, path);
}

bool write_map_svg(
    const std::vector<MapEntry>& entries, const std::string& path,
    const MapView& view,
    std::shared_ptr<ephemeris::PlanetaryEphemeris> planetary_ephemeris) {
    std::vector<ShadowPath> paths;
    std::vector<std::string> labels;
    std::vector<std::string> colors;
    for (const auto& entry : entries) {
        paths.push_back(entry.path);
        labels.push_back(entry.label);
        colors.push_back(entry.color);
    }
    create_parent_directory(path);
    return OccultationMapper::export_global_svg(
        paths, labels, colors, path, std::move(planetary_ephemeris),
        Angle::from_deg(view.center_latitude_deg),
        Angle::from_deg(view.center_longitude_deg), view.zoom);
}

bool write_paths_kml(const std::vector<MapEntry>& entries,
                     const std::string& path) {
    std::vector<ShadowPath> paths;
    std::vector<std::string> labels;
    for (const auto& entry : entries) {
        paths.push_back(entry.path);
        labels.push_back(entry.label);
    }
    create_parent_directory(path);
    return OccultationMapper::export_kml(paths, labels, path);
}

}  // namespace astdyn::pipeline
