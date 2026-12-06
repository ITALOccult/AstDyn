// Residui dell'orbita .eq1 di AstDyS sulle osservazioni .rwo, calcolati dal
// nostro modello di osservazione (nessun fit), contro i residui che AstDyS
// pubblica nello stesso .rwo (colonne Resid). Serve a separare il modello di
// osservazione dal fit.
// Uso: residui_eq1 eq1 rwo bsp sb441 ObsCodes.txt
#include "astdyn/AstDynEngine.hpp"
#include "astdyn/io/CovarianceIO.hpp"
#include "astdyn/coordinates/EquinoctialElements.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

using namespace astdyn;

int main(int argc, char** argv) {
    std::printf("codici osservatori %zu\n", observations::ObservatoryDatabase::getInstance().loadFromMPCFile(argv[5]));
    AstDynConfig cfg;
    cfg.ephemeris_type = EphemerisType::DE441;
    cfg.ephemeris_file = argv[3];
    cfg.asteroid_ephemeris_file = argv[4];
    cfg.integrator_type = IntegratorType::RKF78;
    cfg.tolerance = 1e-14;
    AstDynEngine engine;
    engine.set_config(cfg);
    const int loaded = engine.load_observations(argv[2]);
    auto orb = io::CovarianceIO::read_eq1(argv[1]);
    io::CovarianceIO::to_si(orb);
    coordinates::EquinoctialElements eq(orb.elements(0), orb.elements(1), orb.elements(2), orb.elements(3),
                                        orb.elements(4), orb.elements(5));
    const auto st = eq.to_cartesian();
    const auto t0 = time::to_tdb(time::EpochTT::from_mjd(orb.epoch_mjd_tt));
    const auto state = physics::CartesianStateTyped<core::ECLIPJ2000>::from_si(
        t0, st.position()(0) * 1e3, st.position()(1) * 1e3, st.position()(2) * 1e3,
        st.velocity()(0) * 1e3, st.velocity()(1) * 1e3, st.velocity()(2) * 1e3, constants::GMS_SI);
    orbit_determination::ResidualCalculator<core::ECLIPJ2000> calc(engine.getEphemeris(), engine.propagator());
    calc.set_aberration_correction(false);
    calc.set_light_time_correction(true);
    const auto res = calc.compute_residuals(engine.observations(), state);
    std::printf("osservazioni lette %d, residui %zu\n", loaded, res.size());
    for (const auto& r : res)
        std::printf("res %.6f %+.4f %+.4f %.4f %.4f\n", r.time.mjd(), r.residual_ra.to_arcsec(),
                    r.residual_dec.to_arcsec(), 1.0 / std::sqrt(r.weight_ra) * 206264.806, 1.0 / std::sqrt(r.weight_dec) * 206264.806);
    return 0;
}
