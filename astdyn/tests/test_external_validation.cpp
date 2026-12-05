/**
 * @file test_external_validation.cpp
 * @brief Validazione contro riferimenti ESTERNI e indipendenti.
 *
 * Motivazione: i bug trovati il 2026-07-22 (rotazione terrestre invertita,
 * database osservatori vuoto con fallback silenzioso al geocentro, passo
 * dell'integratore che collassa) erano tutti SILENZIOSI e nessuno dei 170 test
 * esistenti li ha intercettati. Sono emersi solo confrontando i risultati con
 * riferimenti esterni: AstDyS per i residui, JPL Horizons per le posizioni,
 * i primi principi per la rotazione terrestre.
 *
 * Questi test rendono permanente quel confronto.
 *
 * I test che richiedono effemeridi o fixture vengono SALTATI (non falliti) se i
 * dati non sono disponibili, cosi' la suite resta eseguibile ovunque.
 */
#include <gtest/gtest.h>
#include <astdyn/AstDynEngine.hpp>
#include <astdyn/coordinates/ReferenceFrame.hpp>
#include <astdyn/observations/ObservatoryDatabase.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <astdyn/orbit_determination/Residuals.hpp>
#include <astdyn/ephemeris/AsteroidPerturbations.hpp>
#include <astdyn/propagation/ForceField.hpp>
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <cmath>

using namespace astdyn;

namespace {

constexpr double AU_KM = 149597870.700;
constexpr double EPOCA_BK290 = 61200.0;

const char* ephemeris_path() { return std::getenv("ASTDYN_EPHEMERIS_PATH"); }

bool file_esiste(const std::string& p) { return std::ifstream(p).good(); }

physics::KeplerianStateTyped<core::ECLIPJ2000> orbita_bk290() {
    // Elementi AstDyS di 820987 (2015 BK290), epoca MJD 61200.0 TDT
    return physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
        time::EpochTDB::from_mjd(EPOCA_BK290),
        2.68777076554469, 0.103208119159221,
        11.8524777541786, 253.159103985645, 98.1398343280325, 333.016364934386);
}

AstDynEngine engine_standard() {
    AstDynEngine e;
    AstDynConfig c = e.config();
    c.verbose = false;
    c.integrator_type = IntegratorType::RKF78;
    c.tolerance = 1e-12;
    c.propagator_settings.include_planets = true;
    if (ephemeris_path()) c.ephemeris_file = ephemeris_path();
    c.ephemeris_type = EphemerisType::DE441;
    e.set_config(c);
    e.set_initial_orbit(orbita_bk290());
    return e;
}

} // namespace

// ===========================================================================
// 1. Rotazione terrestre — verifica dai PRIMI PRINCIPI
//    Non richiede dati esterni. Avrebbe intercettato il bug del segno di ERA.
// ===========================================================================

TEST(ValidazioneEsterna, RotazioneTerrestreGreenwich) {
    // Un punto sull'equatore a longitudine 0 (Greenwich) sta in ITRF in (R,0,0).
    // Dopo una rotazione terrestre di ERA, in GCRF deve trovarsi in
    //   (R cos ERA, +R sin ERA, 0)
    // Il segno di y e' il discriminante: se negativo, la Terra ruota al contrario.
    const double R = 6378137.0;
    Eigen::Vector3d greenwich_itrf(R, 0.0, 0.0);

    for (double mjd : {51544.5, 51544.75, 51545.0, 60000.0, 61200.0}) {
        auto t = time::EpochUTC::from_mjd(mjd);
        double era = coordinates::ReferenceFrame::computeERA(t, 0.0);
        auto M = coordinates::ReferenceFrame::itrf_to_j2000_simple(t);
        Eigen::Vector3d g = M * greenwich_itrf;

        EXPECT_NEAR(g.x(), R * std::cos(era), 1.0) << "MJD " << mjd;
        EXPECT_NEAR(g.y(), R * std::sin(era), 1.0) << "MJD " << mjd
            << " — segno invertito significa Terra che ruota al contrario";
        EXPECT_NEAR(g.z(), 0.0, 1.0) << "MJD " << mjd;
        EXPECT_NEAR(g.norm(), R, 1.0) << "la rotazione deve conservare il modulo";
    }
}

TEST(ValidazioneEsterna, ERAValoreNotoAJ2000) {
    // Valore IERS di riferimento: ERA = 280.46061838 gradi a J2000.0
    auto t = time::EpochUTC::from_mjd(51544.5);
    double era_deg = coordinates::ReferenceFrame::computeERA(t, 0.0) * 180.0 / M_PI;
    EXPECT_NEAR(era_deg, 280.46061838, 1e-4);
}

// ===========================================================================
// 2. Posizioni contro JPL Horizons
//    Oracoli a MJD INTERI esatti (un disallineamento di mezzo giorno
//    introdurrebbe ~5e-3 AU di errore spurio).
// ===========================================================================

TEST(ValidazioneEsterna, PosizioniBK290ControJPL) {
    if (!ephemeris_path()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH non impostata";

    struct Oracolo { double mjd; double x, y, z; };
    // JPL Horizons, 820987, eliocentrico eclittico J2000, AU
    const std::vector<Oracolo> oracoli = {
        {61200.0,  1.781080307462242, -1.615391586772313,  0.455977411927073},
        {60300.0, -1.848937426673913,  2.158158630411470, -0.502632346804024},
        {59000.0, -2.865115458643380, -0.453250895536448, -0.548392991206623},
        {57388.0, -2.867876932046533, -0.428057998980700, -0.550367845691710},
    };

    for (const auto& o : oracoli) {
        auto e = engine_standard();
        auto k = e.propagate_to(time::EpochTDB::from_mjd(o.mjd));
        // Eigen::Vector3d, not auto: auto keeps an expression that refers to a
        // temporary destroyed at the end of the statement (ASan: stack-use-after-scope).
        const Eigen::Vector3d p = propagation::keplerian_to_cartesian<core::ECLIPJ2000>(k)
                     .position.to_eigen_si() / (AU_KM * 1000.0);
        double err = (p - Eigen::Vector3d(o.x, o.y, o.z)).norm();
        // 1e-5 AU = 1500 km ~ 1 arcsec a 2 AU: soglia larga, coglie i guasti veri
        EXPECT_LT(err, 1e-5) << "MJD " << o.mjd << " — scarto da JPL " << err << " AU";
    }
}

// ===========================================================================
// 3. Residui contro AstDyS — il test piu' importante
//    Copre l'intera catena: effemeridi, frame, tempo-luce, parallasse
//    topocentrica, propagazione. E' il confronto che ha trovato tutti i bug.
// ===========================================================================

TEST(ValidazioneEsterna, ResiduiBK290ControAstDyS) {
    if (!ephemeris_path()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH non impostata";

    std::string rwo;
    if (const char* d = std::getenv("ASTDYN_TEST_DATA")) {
        std::string cand = std::string(d) + "/820987.rwo";
        if (file_esiste(cand)) rwo = cand;
    }
    if (rwo.empty()) {
        for (const char* c : {"tests/data/820987.rwo", "../tests/data/820987.rwo",
                              "../../tests/data/820987.rwo"}) {
            if (file_esiste(c)) { rwo = c; break; }
        }
    }
    if (!file_esiste(rwo)) GTEST_SKIP() << "fixture mancante: " << rwo;

    // Il catalogo osservatori e' NECESSARIO: senza, la riduzione avviene dal
    // geocentro e i residui salgono da 0.199 a 1.35 arcsec. Il test si salta
    // invece di fallire, perche' un dato mancante non e' un errore del codice.
    // Ricerca nei percorsi convenzionali, come fa ioccultcalc.
    {
        std::string oc;
        if (const char* e = std::getenv("ASTDYN_OBSCODES")) {
            if (file_esiste(e)) oc = e;
        }
        if (oc.empty()) {
            const char* home = std::getenv("HOME");
            for (const std::string& c : {
                     std::string(home ? home : "") + "/.ioccultcalc/observatories/ObsCodes.txt",
                     std::string(home ? home : "") + "/.ioccultcalc/ObsCodes.txt"}) {
                if (file_esiste(c)) { oc = c; break; }
            }
        }
        if (oc.empty()) {
            GTEST_SKIP() << "catalogo osservatori non trovato: senza, la riduzione "
                            "avverrebbe dal geocentro e il confronto non avrebbe senso. "
                            "Installarlo con tools/ioccultcalc_setup.py --obscodes";
        }
        observations::ObservatoryDatabase::getInstance().loadFromMPCFile(oc);
    }

    auto e = engine_standard();
    auto cart0 = propagation::keplerian_to_cartesian<core::ECLIPJ2000>(orbita_bk290());
    auto obs = observations::RWOReader::readFile(rwo);
    ASSERT_GT(obs.size(), 50u) << "il .rwo di riferimento deve contenere ~90 osservazioni";

    orbit_determination::ResidualCalculator<core::ECLIPJ2000> rc(e.getEphemeris(),
                                                                 e.propagator());
    auto res = rc.compute_residuals(obs, cart0);
    ASSERT_FALSE(res.empty());

    double somma = 0.0, somma_ra = 0.0, somma_dec = 0.0;
    for (const auto& r : res) {
        somma_ra  += r.residual_ra.to_arcsec();
        somma_dec += r.residual_dec.to_arcsec();
        somma     += std::abs(r.residual_ra.to_arcsec());
    }
    const double n = static_cast<double>(res.size());
    const double medio = somma / n;
    const double bias_ra = somma_ra / n, bias_dec = somma_dec / n;

    // Riferimento AstDyS sullo stesso insieme: |residuo| medio 0.169 arcsec.
    // Misura del 2026-07-22 dopo le correzioni: 0.199 arcsec.
    // Soglia a 0.5: coglie i guasti sistematici senza essere fragile.
    EXPECT_LT(medio, 0.5) << "residuo medio " << medio
        << " arcsec (riferimento AstDyS 0.169). Un valore molto piu' alto indica "
           "un errore sistematico nel modello di osservazione.";

    // I bias devono essere prossimi a zero: un offset costante e' la firma
    // caratteristica di un termine mancante o con segno errato.
    EXPECT_LT(std::abs(bias_ra),  0.3) << "bias sistematico in RA: "  << bias_ra;
    EXPECT_LT(std::abs(bias_dec), 0.3) << "bias sistematico in Dec: " << bias_dec;
}

// ===========================================================================
// 4. Database osservatori — il fallback al geocentro non deve essere silenzioso
// ===========================================================================

TEST(ValidazioneEsterna, DatabaseOsservatoriPopolato) {
    const char* obscodes = std::getenv("ASTDYN_OBSCODES");
    if (!obscodes || !file_esiste(obscodes)) {
        GTEST_SKIP() << "ASTDYN_OBSCODES non disponibile";
    }
    auto& db = observations::ObservatoryDatabase::getInstance();
    size_t n = db.loadFromMPCFile(obscodes);
    EXPECT_GT(n, 2000u) << "il catalogo MPC contiene oltre 2000 codici; "
                           "un numero piccolo significa che si sta usando la "
                           "lista ridotta e molte osservazioni cadranno sul geocentro";

    // codici molto usati nell'astrometria di asteroidi
    for (const char* c : {"691", "F51", "G96", "703", "W68", "D04"}) {
        EXPECT_TRUE(db.getObservatory(c).has_value())
            << "codice " << c << " assente: le sue osservazioni userebbero il "
               "geocentro, perdendo la parallasse topocentrica";
    }
}

// ===========================================================================
// 5. Integratori — concordanza reciproca
//    Metodi indipendenti devono concordare; una divergenza segnala un guasto.
// ===========================================================================

TEST(ValidazioneEsterna, IntegratoriConcordanti) {
    if (!ephemeris_path()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH non impostata";

    const double target = EPOCA_BK290 - 365.0;   // un anno indietro

    auto propaga = [&](IntegratorType tipo) {
        AstDynEngine e;
        AstDynConfig c = e.config();
        c.verbose = false;
        c.integrator_type = tipo;
        c.tolerance = 1e-12;
        c.propagator_settings.include_planets = true;
        c.ephemeris_file = ephemeris_path();
        c.ephemeris_type = EphemerisType::DE441;
        e.set_config(c);
        e.set_initial_orbit(orbita_bk290());
        auto k = e.propagate_to(time::EpochTDB::from_mjd(target));
        return propagation::keplerian_to_cartesian<core::ECLIPJ2000>(k)
                   .position.to_eigen_si() / (AU_KM * 1000.0);
    };

    auto rif = propaga(IntegratorType::RKF78);
    for (auto tipo : {IntegratorType::RK4, IntegratorType::GAUSS,
                      IntegratorType::GRKN64, IntegratorType::AAS}) {
        double err = (propaga(tipo) - rif).norm();
        EXPECT_LT(err, 1e-6) << "scarto da RKF78 su un anno: " << err << " AU";
    }
}

TEST(ValidazioneEsterna, SABA4RifiutatoEsplicitamente) {
    // SABA4 e' difettoso (errore 1.60 AU su 0.1 giorni): deve fallire in modo
    // esplicito, non restituire silenziosamente risultati errati.
    AstDynEngine e;
    AstDynConfig c = e.config();
    c.integrator_type = IntegratorType::SABA4;
    EXPECT_THROW(e.set_config(c), std::runtime_error);
}

// ===========================================================================
// Perturbatori asteroidali: lo SPK e' equatoriale e va ruotato in eclittica.
// Etichettato eclittico senza rotazione, ogni perturbatore stava 23.4 gradi
// fuori posto: la propagazione all'indietro dell'orbita JPL di (3930) mancava
// JPL di 2718 km nel 1949, peggio che senza perturbatori.
// ===========================================================================

TEST(ValidazioneEsterna, CerereDalloSPKInEclitticaComeJPL) {
    const char* spk = std::getenv("ASTDYN_ASTEROID_SPK");
    if (!spk || !file_esiste(spk)) GTEST_SKIP() << "ASTDYN_ASTEROID_SPK non impostata";
    ephemeris::AsteroidPerturbations perturbatori;
    perturbatori.loadAstDynDefaultSet();
    perturbatori.loadSPK(spk);
    const auto& elenco = perturbatori.getAsteroids();
    const auto cerere = std::find_if(elenco.begin(), elenco.end(), [](const auto& a) { return a.naif_id == 2000001; });
    ASSERT_NE(cerere, elenco.end());
    // Horizons, (1) Ceres eliocentrico, eclittica J2000, JD 2451545.0 TDB [km]
    const Eigen::Vector3d jpl_km(-3.559423585024965E+08, 1.190030175899910E+08, 6.926464763213266E+07);
    const Eigen::Vector3d nostro_km =
        perturbatori.getPosition(*cerere, time::EpochTDB::from_jd(2451545.0)).to_eigen_si() / 1000.0;
    // 8 km misurati: sb441-n16 porta la soluzione di Cerere del 2021, Horizons
    // quella attuale. L'errore di frame valeva ~1.5e8 km.
    EXPECT_LT((nostro_km - jpl_km).norm(), 50.0) << "scarto " << (nostro_km - jpl_km).norm() << " km";
}

// ===========================================================================
// IOD di Gauss su osservazioni reali di (203) Pompeja (AstDyS .rwo).
// Regressione: GaussIOD divideva i vettori dell'osservatore (metri) per
// constants::AU (km), quindi 1000 volte troppo grandi: a = -1e-6 AU,
// e = 1.8e9. Con la correzione: a = 2.487 AU, e = 0.016, i = 3.215 deg
// (orbita AstDyS: 2.7385 AU, 0.0611, 3.1721 deg). La IOD da tre
// osservazioni e' approssimata: le soglie controllano un'orbita fisica,
// non la precisione di un fit.
// ===========================================================================
TEST(ValidazioneEsterna, IODGaussPompejaOrbitaFisica) {
    if (!ephemeris_path()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH non impostata";
    std::string rwo;
    if (const char* d = std::getenv("ASTDYN_TEST_DATA")) rwo = std::string(d) + "/pompeja_203_recent100.rwo";
    if (!file_esiste(rwo)) GTEST_SKIP() << "fixture mancante: " << rwo;
    if (const char* oc = std::getenv("ASTDYN_OBSCODES")) {
        observations::ObservatoryDatabase::getInstance().loadFromMPCFile(oc);
    }
    AstDynEngine engine;
    AstDynConfig cfg = engine.config();
    cfg.ephemeris_type = EphemerisType::DE441;
    cfg.ephemeris_file = ephemeris_path();
    cfg.verbose = false;
    engine.set_config(cfg);
    ASSERT_GE(engine.load_observations(rwo), 3);
    const auto k = engine.initial_orbit_determination();
    EXPECT_NEAR(k.a.to_au(), 2.7385, 0.3);
    EXPECT_LT(k.e, 0.2);
    EXPECT_NEAR(k.i.to_deg(), 3.1721, 0.2);
}

// ===========================================================================
// J2 terrestre: punto a 7000 km dal centro della Terra sul piano equatoriale
// J2000. L'accelerazione J2 attesa e' radiale verso la Terra, di modulo
// 1.5 J2 GM_E R_E^2 / r^4. Regressione: il vecchio termine era solo radiale
// per costruzione ma calcolato attorno a una posizione della Terra sbagliata
// (Sole sottratto due volte, frame equatoriale contro eclittico).
// ===========================================================================
TEST(ValidazioneEsterna, J2TerrestreValoreAnalitico) {
    if (!ephemeris_path()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH non impostata";
    AstDynEngine engine;
    AstDynConfig cfg = engine.config();
    cfg.ephemeris_type = EphemerisType::DE441;
    cfg.ephemeris_file = ephemeris_path();
    cfg.verbose = false;
    engine.set_config(cfg);

    propagation::PropagatorSettings settings;
    settings.include_planets = false;
    settings.include_moon = false;
    settings.include_asteroids = false;
    settings.include_relativity = false;
    settings.include_sun_j2 = false;
    settings.include_earth_j2 = true;
    const propagation::ForceField field(settings, engine.getEphemeris());

    const auto t = time::EpochTDB::from_mjd(61200.0);
    constexpr double AU_M = constants::AU * 1000.0;
    const Eigen::Vector3d earth_eq =
        engine.getEphemeris()->getPosition(ephemeris::CelestialBody::EARTH, t).to_eigen_si() / AU_M;
    const double r_au = 7000.0 / constants::AU;
    const Eigen::Vector3d point_eq = earth_eq + Eigen::Vector3d(r_au, 0.0, 0.0);
    const Eigen::Matrix3d R = coordinates::ReferenceFrame::j2000_to_ecliptic(t);
    const Eigen::Vector3d pos_ecl = R * point_eq;

    const Eigen::Vector3d total = field.total_acceleration(t, pos_ecl, Eigen::Vector3d::Zero());
    const Eigen::Vector3d central = -settings.central_body_gm * pos_ecl / std::pow(pos_ecl.norm(), 3);
    const double re = constants::R_EARTH_EQUATORIAL / constants::AU;
    const double expected = -1.5 * constants::EARTH_J2 * constants::GM_EARTH_AU * re * re / std::pow(r_au, 4);
    const Eigen::Vector3d expected_eq(expected, 0.0, 0.0);
    const Eigen::Vector3d j2 = R.transpose() * (total - central);
    EXPECT_NEAR(j2.x(), expected_eq.x(), 1e-6 * std::abs(expected));
    EXPECT_NEAR(j2.y(), 0.0, 1e-6 * std::abs(expected));
    EXPECT_NEAR(j2.z(), 0.0, 1e-6 * std::abs(expected));
}

// ===========================================================================
// Yarkovsky (modello di Marsden come JPL) su (99942) Apophis.
// Oracolo: JPL Horizons, soluzione JPL#220 (A1 = 4.999999873689e-13,
// A2 = -2.901766720242e-14 AU/d^2, perturbatori SB441-N16), vettori
// eliocentrici eclittici J2000 scaricati il 2026-12-05.
// Si parte dallo stato Horizons a JD 2461200.5 e si propaga a +-1 e +-2 anni,
// tutti prima del passaggio ravvicinato del 2029.
// ===========================================================================

namespace {

struct ApophisOracle { double jd; Eigen::Vector3d pos_au; };

const Eigen::Vector3d APOPHIS_POS0_AU(-9.239966398806005E-01, 5.912206763635087E-01, -5.340428779469323E-02);
const Eigen::Vector3d APOPHIS_VEL0_AU_D(-8.138789687781776E-03, -1.231260540349406E-02, 4.647358984542194E-04);
constexpr double APOPHIS_EPOCH_JD = 2461200.5;
constexpr double APOPHIS_A1_AU_D2 = 4.999999873689E-13;
constexpr double APOPHIS_A2_AU_D2 = -2.901766720242E-14;

const std::vector<ApophisOracle>& apophis_oracles() {
    static const std::vector<ApophisOracle> oracles = {
        {2460470.5, { 2.338600864890857E-01,  9.040928054311317E-01, -4.271874970150146E-02}},
        {2460835.5, {-4.329284593634027E-01,  9.554553288136780E-01, -6.123302174135316E-02}},
        {2461565.5, {-1.066180332980567E+00,  2.357576465296908E-03, -2.533249764493086E-02}},
        {2461930.5, {-7.689951549478548E-01, -5.786146110029923E-01,  1.271596895141167E-02}},
    };
    return oracles;
}

/// Largest distance from Horizons over the four dates, in km.
double apophis_max_error_km(bool is_yarkovsky_on, const char* asteroid_spk) {
    constexpr double AU_M = AU_KM * 1000.0;
    double max_error_km = 0.0;
    for (const auto& oracle : apophis_oracles()) {
        AstDynEngine engine;
        AstDynConfig cfg = engine.config();
        cfg.verbose = false;
        cfg.integrator_type = IntegratorType::RKF78;
        cfg.tolerance = 1e-13;
        cfg.ephemeris_type = EphemerisType::DE441;
        cfg.ephemeris_file = ephemeris_path();
        cfg.asteroid_ephemeris_file = asteroid_spk;
        cfg.propagator_settings.include_planets = true;
        cfg.propagator_settings.include_asteroids = true;
        cfg.propagator_settings.asteroid_count = 16;
        cfg.propagator_settings.asteroid_ephemeris_file = asteroid_spk;
        cfg.propagator_settings.include_yarkovsky = is_yarkovsky_on;
        cfg.propagator_settings.yarkovsky_a1 = APOPHIS_A1_AU_D2;
        cfg.propagator_settings.yarkovsky_a2 = APOPHIS_A2_AU_D2;
        engine.set_config(cfg);
        const Eigen::Vector3d pos_m = APOPHIS_POS0_AU * AU_M;
        const Eigen::Vector3d vel_m_s = APOPHIS_VEL0_AU_D * (AU_M / constants::SECONDS_PER_DAY);
        const auto start = physics::CartesianStateTyped<core::ECLIPJ2000>::from_si(
            time::EpochTDB::from_jd(APOPHIS_EPOCH_JD), pos_m.x(), pos_m.y(), pos_m.z(),
            vel_m_s.x(), vel_m_s.y(), vel_m_s.z());
        engine.set_initial_orbit(propagation::cartesian_to_keplerian<core::ECLIPJ2000>(start));
        const auto k = engine.propagate_to(time::EpochTDB::from_jd(oracle.jd));
        const Eigen::Vector3d pos_au =
            propagation::keplerian_to_cartesian<core::ECLIPJ2000>(k).position.to_eigen_si() / AU_M;
        const double error_km = (pos_au - oracle.pos_au).norm() * AU_KM;
        std::cout << "[apophis] yarkovsky=" << is_yarkovsky_on << " JD " << oracle.jd
                  << " error " << error_km << " km\n";
        max_error_km = std::max(max_error_km, error_km);
    }
    return max_error_km;
}

} // namespace

TEST(ValidazioneEsterna, YarkovskyApophisControJPL220) {
    const char* spk = std::getenv("ASTDYN_ASTEROID_SPK");
    if (!ephemeris_path()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH non impostata";
    if (!spk || !file_esiste(spk)) GTEST_SKIP() << "ASTDYN_ASTEROID_SPK non impostata";
    const double without_km = apophis_max_error_km(false, spk);
    const double with_km = apophis_max_error_km(true, spk);
    std::cout << "[apophis] max error without " << without_km << " km, with " << with_km << " km\n";
    // Measured 2026-12-05: without 8.90 km, with 0.063 km (worst of the four dates).
    EXPECT_GT(without_km, 1.0);
    EXPECT_LT(with_km, 0.2);
}
