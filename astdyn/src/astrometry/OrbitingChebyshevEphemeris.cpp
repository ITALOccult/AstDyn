/**
 * @file OrbitingChebyshevEphemeris.cpp
 * @brief Effemeride di un satellite propagato sulla sua orbita mutua.
 */

#include "astdyn/astrometry/OrbitingChebyshevEphemeris.hpp"
#include "astdyn/catalog/CatalogIntegration.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/AstDynEngine.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/astrometry/DailySegmentSpans.hpp"
#include "astdyn/astrometry/MutualOrbitConstants.hpp"
#include <cmath>
#include <stdexcept>
#include <algorithm>

namespace astdyn::astrometry {

namespace {

using constants::DEG_TO_RAD;
using constants::PI;
using constants::SECONDS_PER_DAY;
using constants::TWO_PI;

/// Risolve l'equazione di Keplero  E - e sin E = M  con Newton-Raphson.
/// Ritorna l'anomalia eccentrica in radianti.
double risolvi_keplero(double M, double e) {
    // normalizzazione in [-pi, pi] per una partenza vicina alla soluzione
    M = std::fmod(M, TWO_PI);
    if (M > PI) M -= TWO_PI;
    if (M < -PI) M += TWO_PI;

    // stima iniziale: per e piccola E ~ M; per e grande conviene partire da pi
    double E = (e < KEPLER_HIGH_ECCENTRICITY) ? M : PI;

    for (int i = 0; i < KEPLER_MAX_ITERATIONS; ++i) {
        const double f = E - e * std::sin(E) - M;
        const double fp = 1.0 - e * std::cos(E);
        const double dE = f / fp;
        E -= dE;
        if (std::abs(dE) < KEPLER_TOLERANCE_RAD) break;
    }
    return E;
}

/// Posizione nel piano orbitale (x verso il pericentro) [km].
Eigen::Vector2d posizione_nel_piano(
    const OrbitingChebyshevEphemeris::OrbitaMutua& orb, time::EpochTDB t) {
    const double mu =
        OrbitingChebyshevEphemeris::mu_dal_periodo(orb.a_km, orb.period_days);
    // moto medio e anomalia media all'istante richiesto
    const double n = std::sqrt(mu / (orb.a_km * orb.a_km * orb.a_km));  // rad/s
    const double dt = (t.mjd() - orb.epoch.mjd()) * SECONDS_PER_DAY;    // s
    const double M = orb.M_deg * DEG_TO_RAD + n * dt;
    const double E = risolvi_keplero(M, orb.e);
    const double fattore = std::sqrt(1.0 - orb.e * orb.e);
    return {orb.a_km * (std::cos(E) - orb.e),
            orb.a_km * fattore * std::sin(E)};
}

/// Rotazione dal piano orbitale: R_z(-nodo) R_x(-i) R_z(-peri).
Eigen::Vector3d ruota_dal_piano(
    const OrbitingChebyshevEphemeris::OrbitaMutua& orb,
    const Eigen::Vector2d& p) {
    const double om = orb.peri_deg * DEG_TO_RAD;
    const double On = orb.node_deg * DEG_TO_RAD;
    const double in = orb.i_deg * DEG_TO_RAD;
    const double co = std::cos(om), so = std::sin(om);
    const double cO = std::cos(On), sO = std::sin(On);
    const double ci = std::cos(in), si = std::sin(in);
    return {(cO * co - sO * so * ci) * p.x() +
                (-cO * so - sO * co * ci) * p.y(),
            (sO * co + cO * so * ci) * p.x() +
                (-sO * so + cO * co * ci) * p.y(),
            (so * si) * p.x() + (co * si) * p.y()};
}

/// Posizione eliocentrica del satellite [km]: primario propagato piu'
/// vettore relativo.
catalog::FornitorePosizione posizione_satellite(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& primary_elements,
    const OrbitingChebyshevEphemeris::OrbitaMutua& orbita,
    const astdyn::AstDynConfig& config) {
    // Un motore dedicato, costruito una volta sola: ricrearlo per ogni
    // campione costerebbe caro.
    auto motore = std::make_shared<AstDynEngine>();
    motore->set_config(config);
    motore->set_initial_orbit(primary_elements);
    return [motore, orbita](double et_tdb) -> Eigen::Vector3d {
        const double jd = et_tdb / SECONDS_PER_DAY + constants::JD2000;
        const time::EpochTDB t = time::EpochTDB::from_jd(jd);
        auto kep = motore->propagate_to(t);
        auto cart = propagation::keplerian_to_cartesian<core::ECLIPJ2000>(kep);
        const Eigen::Vector3d r_primario =
            cart.position.to_eigen_si() / constants::METERS_PER_KM;  // km
        const auto rel =
            OrbitingChebyshevEphemeris::vettore_relativo(orbita, t);
        return r_primario + rel;
    };
}

}  // namespace

double OrbitingChebyshevEphemeris::mu_dal_periodo(double a_km,
                                                  double period_days) {
    if (a_km <= 0.0 || period_days <= 0.0) {
        throw std::invalid_argument(
            "OrbitingChebyshevEphemeris: semiasse e periodo dell'orbita mutua "
            "devono "
            "essere positivi (a=" +
            std::to_string(a_km) + " km, P=" + std::to_string(period_days) +
            " d)");
    }
    const double P = period_days * SECONDS_PER_DAY;                // s
    return FOUR_PI_SQUARED * a_km * a_km * a_km / (P * P);  // km^3/s^2
}

Eigen::Vector3d OrbitingChebyshevEphemeris::vettore_relativo(
    const OrbitaMutua& orb, time::EpochTDB t) {
    Eigen::Vector3d r = ruota_dal_piano(orb, posizione_nel_piano(orb, t));
    // I parametri pubblicati sono di norma riferiti all'equatore J2000, mentre
    // la libreria lavora in eclittica: la conversione va fatta esplicitamente,
    // altrimenti l'orbita risulta ruotata di ~23.4 gradi e le tracce finiscono
    // altrove in modo credibile.
    if (orb.piano == PianoRiferimento::Equatoriale) {
        const auto R =
            coordinates::ReferenceFrame::get_rotation<core::GCRF,
                                                      core::ECLIPJ2000>(t);
        r = R.to_eigen() * r;
    }
    return r;
}

OrbitingChebyshevEphemeris::OrbitingChebyshevEphemeris(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& primary_elements,
    const OrbitaMutua& orbita, const ChebyshevWindow& window,
    const astdyn::AstDynConfig& config)
    : start_epoch_(window.start), end_epoch_(window.end) {
    jd_start_ = window.start.jd();
    jd_end_ = window.end.jd();

    if (jd_end_ <= jd_start_) {
        throw std::invalid_argument(
            "OrbitingChebyshevEphemeris: end_time deve seguire start_time");
    }
    const auto posizione =
        posizione_satellite(primary_elements, orbita, config);
    // Segmenti giornalieri, come per gli altri corpi: un satellite con periodo
    // di qualche giorno percorre in un giorno una frazione modesta di orbita.
    for (const SegmentSpan& span : daily_segment_spans(jd_start_, jd_end_))
        segments_.push_back(catalog::fit_chebyshev_da_posizione(
            posizione,
            {time::EpochTDB::from_jd(span.center_jd), span.duration_days,
             window.degree},
            config.ephemeris_file));
}

std::tuple<double, double, double> OrbitingChebyshevEphemeris::evaluate(
    time::EpochTDB epoch) const {
    return get_segment(epoch).evaluate_all(epoch.jd());
}

std::pair<std::tuple<double, double, double>,
          std::tuple<double, double, double>>
OrbitingChebyshevEphemeris::evaluate_full(time::EpochTDB epoch) const {
    return get_segment(epoch).evaluate_full(epoch.jd());
}

const catalog::ChebyshevSegment& OrbitingChebyshevEphemeris::get_segment(
    time::EpochTDB epoch) const {
    const double jd = epoch.jd();
    if (jd < jd_start_ || jd > jd_end_) {
        throw std::out_of_range(
            "OrbitingChebyshevEphemeris: epoca fuori intervallo");
    }
    size_t idx = static_cast<size_t>(std::floor(jd - jd_start_));
    if (idx >= segments_.size()) idx = segments_.size() - 1;
    return segments_[idx];
}

}  // namespace astdyn::astrometry
