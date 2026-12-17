#include <astdyn/AstDyn.hpp>
#include <astdyn/observations/MPCReader.hpp>
#include <iostream>

using namespace astdyn;
using namespace astdyn::physics;
using namespace astdyn::core;

int main(int argc, char* argv[]) {
    // 1. Initial guess (Cartesian, AU and AU/day)
    Eigen::Matrix<double, 6, 1> y0;
    y0 << 1.1, 0.2, 0.05, -0.01, 0.02, 0.005;
    auto initial_guess = CartesianStateTyped<GCRF>::from_au_aud(
        time::EpochTDB::from_mjd(60000.0), y0, GravitationalParameter::sun());

    // 2. Load observations (MPC 80-column file)
    auto obs = observations::MPCReader::readFile(argv[1]);

    // 3. Setup Differential Corrector
    auto ephem = std::make_shared<ephemeris::PlanetaryEphemeris>();
    ephem->setProvider(std::make_shared<ephemeris::DE441Provider>(argv[2]));
    auto integrator = std::make_shared<propagation::RKF78Integrator>(0.1, 1e-12);
    auto prop = std::make_shared<propagation::Propagator>(integrator, ephem);

    auto rc = std::make_shared<orbit_determination::ResidualCalculator<GCRF>>(ephem, prop);
    auto stm = std::make_shared<orbit_determination::StateTransitionMatrix<GCRF>>(prop, ephem);

    orbit_determination::DifferentialCorrector<GCRF> dc(rc, stm);
    orbit_determination::DifferentialCorrectorSettings settings;
    settings.verbose = true;

    // 4. Solve
    auto result = dc.fit(obs, initial_guess, settings);

    // 5. Results
    result.print();
    if (result.converged) {
        std::cout << "Final distance: " << result.final_state.position.norm().to_km() << " km\n";
    }
    return 0;
}
