/**
 * @file fit_orbit.cpp
 * @brief Fits an orbit to the observations of an AstDyS .rwo file, starting
 * from the .eq1 orbit, and prints the residuals and the uncertainty of the
 * result.
 *
 *   fit_orbit <orbit.eq1> <observations.rwo> <ObsCodes.txt>
 *
 * "Fit as AstDyS": the observations AstDyS selected in the .rwo, with its a
 * priori weights and no outlier rejection of our own. The MPC observatory codes
 * are needed: without them observations would be reduced from the geocentre, so
 * the fit stops with an error instead. Needs ASTDYN_EPHEMERIS_PATH and
 * ASTDYN_ASTEROID_SPK (see propagate_orbit.cpp) and the MPC ObsCodes file
 * (tools/ioccultcalc_setup.py --obscodes). Example with the validation data:
 *
 *   fit_orbit astdyn/validation/data/astdys/420248.eq1
 * astdyn/validation/data/astdys/420248.rwo \
 *             ~/.ioccultcalc/observatories/ObsCodes.txt
 */
#include "example_setup.hpp"

#include <astdyn/observations/ObservatoryDatabase.hpp>

#include <cmath>
#include <cstdio>
#include <exception>

using namespace astdyn;

namespace {

void print_fit(const OrbitDeterminationResult& fit) {
    std::printf("converged: %s after %d iterations\n",
                fit.converged ? "yes" : "no", fit.num_iterations);
    if (!fit.exit_reason.empty())
        std::printf("exit reason: %s\n", fit.exit_reason.c_str());
    std::printf(
        "observations used: %d   RMS: %.3f arcsec   reduced chi^2: %.3f\n",
        fit.num_observations, fit.rms_total_arcsec, fit.reduced_chi_squared);
    std::printf("a = %.10f AU  e = %.10f  i = %.7f deg\n", fit.orbit.a.to_au(),
                fit.orbit.e, fit.orbit.i.to_deg());
    // Covariance of the Cartesian state, AU and AU/day: square root of the
    // position block's trace.
    const double position_sigma_km =
        std::sqrt(fit.covariance.topLeftCorner<3, 3>().trace()) * constants::AU;
    std::printf("1-sigma heliocentric position at the epoch: %.3f km\n",
                position_sigma_km);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::fprintf(
            stderr,
            "usage: fit_orbit <orbit.eq1> <observations.rwo> <ObsCodes.txt>\n");
        return 1;
    }
    try {
        observations::ObservatoryDatabase::getInstance().loadFromMPCFile(
            argv[3]);
        AstDynConfig config = examples::full_force_model();
        config.fit_use_rwo_selection = true;
        AstDynEngine engine(config);
        engine.set_initial_orbit(examples::read_astdys_orbit(argv[1]));
        engine.load_observations(argv[2]);
        print_fit(engine.fit_orbit());
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "fit_orbit: %s\n", error.what());
        return 1;
    }
}
