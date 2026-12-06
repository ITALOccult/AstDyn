// AAS contro RKF78 (tolleranza 1e-14) su Icarus, stesso modello di forze, per isolare
// quale termine degrada AAS: tutto, senza relativita', senza Yarkovsky, senza nessuno dei due.
#include <astdyn/AstDynEngine.hpp>
#include <astdyn/core/Constants.hpp>
#include <astdyn/propagation/Propagator.hpp>
#include <astdyn/propagation/AASIntegrator.hpp>
#include <cmath>
#include <cstdio>
#include <cstdlib>
using namespace astdyn; using namespace astdyn::propagation;
int main() {
    AstDynEngine engine; AstDynConfig cfg = engine.config(); cfg.verbose = false;
    cfg.ephemeris_type = EphemerisType::DE441; cfg.ephemeris_file = std::getenv("ASTDYN_EPHEMERIS_PATH");
    cfg.asteroid_ephemeris_file = std::getenv("ASTDYN_ASTEROID_SPK");
    auto& s = cfg.propagator_settings;
    s.include_planets = s.include_moon = s.include_relativity = s.include_earth_j2 = s.include_sun_j2 = s.include_asteroids = true;
    s.asteroid_count = 16; s.asteroid_ephemeris_file = cfg.asteroid_ephemeris_file;
    engine.set_config(cfg);
    const double AU_M = constants::AU * 1000.0, jd0 = 2461200.5;
    const Eigen::Vector3d r0(7.670755802854614E-01, -2.730873511117681E-01, -3.263776658387058E-01), v0(-1.100205046233919E-02, 1.598341538427160E-02, 4.862772617478283E-03);
    const Eigen::Vector3d p = r0 * AU_M, v = v0 * (AU_M / constants::SECONDS_PER_DAY);
    const auto start = physics::CartesianStateTyped<core::ECLIPJ2000>::from_si(time::EpochTDB::from_jd(jd0), p.x(), p.y(), p.z(), v.x(), v.y(), v.z());
    const auto target = time::EpochTDB::from_jd(jd0 + 365.0);
    for (int variant = 0; variant < 4; ++variant) {
        PropagatorSettings st = engine.config().propagator_settings;
        st.include_yarkovsky = (variant == 0 || variant == 1); st.yarkovsky_a2 = -3.75258537133E-15;
        st.include_relativity = (variant == 0 || variant == 2);
        Propagator ref(std::make_shared<RKF78Integrator>(0.1, 1e-14), engine.getEphemeris(), st);
        const Eigen::Vector3d r_ref = ref.propagate_cartesian(start, target).position.to_eigen_si();
        for (double prec : {1e-3, 1e-4}) {
            Propagator aas(std::make_shared<AASIntegrator>(prec, std::vector<double>{constants::GMS}), engine.getEphemeris(), st);
            const double err = (aas.propagate_cartesian(start, target).position.to_eigen_si() - r_ref).norm() / 1000.0;
            std::printf("relativita'=%d yarkovsky=%d precisione=%g: AAS - RKF78 = %.4f km\n", st.include_relativity, st.include_yarkovsky, prec, err);
        }
    }
}
