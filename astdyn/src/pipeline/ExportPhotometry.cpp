#include <cmath>
#include <iostream>

#include "ExportConstants.hpp"
#include "ExportSections.hpp"
#include "astdyn/catalog/GaiaDR3Catalog.hpp"
#include "astdyn/catalog/GaiaToJohnson.hpp"
#include "astdyn/io/NetworkPolicy.hpp"

namespace astdyn::pipeline::export_sections {
namespace {

using namespace occelmnt;

bool has_colour(const catalog::StarPhotometry& photometry) {
    return is_usable_magnitude(photometry.bp_mag) &&
           is_usable_magnitude(photometry.rp_mag);
}

/// G, BP e RP della stella: dal catalogo se le ha, altrimenti dall'archivio
/// Gaia (il nostro estratto SQLite porta solo la G).
catalog::StarPhotometry gaia_photometry(const catalog::Star& star) {
    catalog::StarPhotometry photometry{star.g_mag, star.bp_mag, star.rp_mag};
    if (has_colour(photometry)) return photometry;
    if (auto archived = catalog::GaiaDR3Catalog::instance().fetch_photometry(
            star.source_id))
        photometry = *archived;
    // Anche una lista --star senza BP/RP restituisce una fotometria (solo G):
    // l'avviso va dato su quello che manca, non su come lo si e' cercato.
    if (!has_colour(photometry) && io::is_offline_mode())
        std::cerr << "[stelle] off-line: Gaia DR3 " << star.source_id
                  << " senza BP/RP locali, V = G (nessun colore)\n";
    return photometry;
}

/// Durante l'evento si vede il solo asteroide, prima la luce combinata.
double magnitude_drop(double star_mag, double asteroid_mag) {
    const double combined =
        -POGSON_RATIO *
        std::log10(std::pow(TEN, -POGSON_EXPONENT * star_mag) +
                   std::pow(TEN, -POGSON_EXPONENT * asteroid_mag));
    return asteroid_mag - combined;
}

}  // namespace

bool is_usable_magnitude(double magnitude) {
    // Lo ZERO va escluso esplicitamente: e' il valore che restano i campi mai
    // popolati (GaiaStar non li inizializza e il lettore SQLite non li scrive,
    // perche' il catalogo ha la sola banda G). Escluderlo costa la possibilita'
    // di rappresentare una stella di magnitudine esattamente 0.00 — Vega ne ha
    // 0.03 — ma quel caso non si distingue comunque da un campo vuoto.
    if (magnitude == 0.0) return false;
    return magnitude > BRIGHTEST_USABLE_MAG && magnitude < FAINTEST_USABLE_MAG;
}

/// Occult4 vuole V e R di Johnson-Cousins, non G/BP/RP: senza colore la G resta
/// il surrogato di V. La B si lascia assente: lo scrittore la ricava da V e R
/// con la relazione di Occult4, come fa Occult4 stesso per le stelle Gaia.
void assign_star_magnitudes(const catalog::Star& star, OccultationEvent& ev) {
    const auto photometry = gaia_photometry(star);
    ev.mag_b = MAG_ABSENT;
    ev.mag_v =
        is_usable_magnitude(photometry.g_mag) ? photometry.g_mag : MAG_ABSENT;
    ev.mag_r = MAG_ABSENT;
    ev.is_mag_v_from_g = !has_colour(photometry);
    if (!is_usable_magnitude(photometry.g_mag) || !has_colour(photometry))
        return;
    const double bp_rp_mag = photometry.bp_mag - photometry.rp_mag;
    if (auto v = catalog::johnson_v_from_gaia(photometry.g_mag, bp_rp_mag))
        ev.mag_v = *v;
    if (auto r = catalog::cousins_r_from_gaia(photometry.g_mag, bp_rp_mag))
        ev.mag_r = *r;
}

/// Ogni banda si calcola solo se la magnitudine stellare corrispondente c'e'
/// (anche ricavata, con la relazione di Occult4 R = 1.54 V - 0.54 B): con
/// mag_r assente il calcolo dava 21.11.
void assign_magnitude_drops(OccultationEvent& ev) {
    double star_r_mag = ev.mag_r;
    if (!is_usable_magnitude(star_r_mag) && is_usable_magnitude(ev.mag_b) &&
        is_usable_magnitude(ev.mag_v)) {
        star_r_mag = R_FROM_V * ev.mag_v - R_FROM_B * ev.mag_b;
    }
    const bool is_object_mag_known = ev.object_mag > OBJECT_MAG_UNKNOWN;
    if (!is_object_mag_known) return;
    if (is_usable_magnitude(ev.mag_v))
        ev.mag_drop_v = magnitude_drop(ev.mag_v, ev.mag_v_asteroid);
    if (is_usable_magnitude(star_r_mag))
        ev.mag_drop_r = magnitude_drop(star_r_mag, ev.mag_r_asteroid);
}

}  // namespace astdyn::pipeline::export_sections
