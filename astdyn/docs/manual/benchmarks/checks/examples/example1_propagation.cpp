#include <astdyn/AstDyn.hpp>
#include <iostream>

using namespace astdyn;
using namespace astdyn::physics;
using namespace astdyn::core;
using namespace astdyn::time;
using namespace astdyn::propagation;

int main(int argc, char* argv[]) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <planetary.bsp>\n";
        return 1;
    }

    // 1. Initial orbit: (203) Pompeja, AstDyS-2 elements (ecliptic J2000),
    //    epoch MJD 61000 (tools/203_astdys_latest.eq1)
    auto initial = KeplerianStateTyped<ECLIPJ2000>::from_traditional(
        EpochTDB::from_mjd(61000.0),
        {2.738524993, 0.06109718107, 3.172079174,
         347.5959599, 59.96170858, 64.7651381},
        GravitationalParameter::sun()
    );

    // 2. Propagator: default force model (planets, Moon, asteroids, relativity)
    PropagatorSettings settings;
    settings.include_planets = true;
    settings.include_relativity = true;

    auto integrator = std::make_shared<RKF78Integrator>(0.1, 1e-12);
    auto ephem = std::make_shared<ephemeris::PlanetaryEphemeris>();
    ephem->setProvider(std::make_shared<ephemeris::DE441Provider>(argv[1]));

    Propagator prop(integrator, ephem, settings);

    // 3. Propagate 1 year
    auto target_epoch = initial.epoch + TimeDuration::from_days(365.25);
    auto final_state = prop.propagate_keplerian(initial, target_epoch);

    // 4. Results
    std::cout << "Initial a: " << initial.a.to_au() << " AU\n";
    std::cout << "Final a:   " << final_state.a.to_au() << " AU\n";
    std::cout << "Change:    " << (final_state.a - initial.a).to_km() << " km\n";
    std::cout << "Steps:     " << prop.statistics().num_steps << "\n";

    return 0;
}
