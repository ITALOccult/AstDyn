#include <astdyn/AstDyn.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

using namespace astdyn;
using namespace astdyn::physics;
using namespace astdyn::core;

int main(int argc, char* argv[]) {
    // Initial elements: (203) Pompeja, AstDyS-2, ecliptic J2000
    auto kep = KeplerianStateTyped<ECLIPJ2000>::from_traditional(
        time::EpochTDB::from_mjd(61000.0),
        {2.738524993, 0.06109718107, 3.172079174,
         347.5959599, 59.96170858, 64.7651381});
    auto state0 = propagation::keplerian_to_cartesian(kep);

    // Setup propagator (default force model)
    auto ephem = std::make_shared<ephemeris::PlanetaryEphemeris>();
    ephem->setProvider(std::make_shared<ephemeris::DE441Provider>(argv[1]));
    auto integrator = std::make_shared<propagation::RKF78Integrator>(0.1, 1e-12);
    propagation::Propagator prop(integrator, ephem);

    // Daily epochs for 30 days
    std::vector<time::EpochTDB> epochs;
    for (int day = 0; day <= 30; ++day) {
        epochs.push_back(time::EpochTDB::from_mjd(61000.0 + day));
    }
    auto ephemeris = prop.propagate_ephemeris(state0, epochs);

    // Write to file (heliocentric ecliptic J2000, AU and AU/day)
    std::ofstream outfile("pompeja_ephemeris.txt");
    outfile << std::fixed << std::setprecision(6);
    outfile << "# Ephemeris for Pompeja\n";
    outfile << "# Epoch (MJD TDB)  X (AU)  Y (AU)  Z (AU)  VX (AU/d)  VY (AU/d)  VZ (AU/d)\n";
    for (const auto& state : ephemeris) {
        Eigen::VectorXd y = state.to_eigen_au_aud();
        outfile << std::setw(14) << state.epoch.mjd();
        for (int k = 0; k < 6; ++k) outfile << "  " << std::setw(12) << y[k];
        outfile << "\n";
    }
    std::cout << "Generated " << ephemeris.size() << " states\n";
    return 0;
}
