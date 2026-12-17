#include <astdyn/AstDyn.hpp>
#include <iostream>

using namespace astdyn;
using namespace astdyn::physics;
using namespace astdyn::core;

int main(int argc, char* argv[]) {
    // 1. Propagator (default force model) and STM engine
    auto ephem = std::make_shared<ephemeris::PlanetaryEphemeris>();
    ephem->setProvider(std::make_shared<ephemeris::DE441Provider>(argv[1]));
    auto integrator = std::make_shared<propagation::RKF78Integrator>(0.1, 1e-12);
    auto prop = std::make_shared<propagation::Propagator>(integrator, ephem);
    orbit_determination::StateTransitionMatrix<ECLIPJ2000> stm(prop, ephem);

    // 2. Initial state: (203) Pompeja, AstDyS-2 elements at MJD 61000
    auto kep = KeplerianStateTyped<ECLIPJ2000>::from_traditional(
        time::EpochTDB::from_mjd(61000.0),
        {2.738524993, 0.06109718107, 3.172079174,
         347.5959599, 59.96170858, 64.7651381});
    auto initial = propagation::keplerian_to_cartesian(kep);

    // 3. Propagate state and STM for 60 days
    auto result = stm.compute(initial, time::EpochTDB::from_mjd(61060.0));

    // 4. Sensitivity of the final position to the initial position
    std::cout << "STM determinant: " << result.phi.determinant() << "\n";
    std::cout << "Sensitivity dr(tf)/dr(t0):\n" << result.phi.block<3,3>(0,0) << "\n";
    return 0;
}
