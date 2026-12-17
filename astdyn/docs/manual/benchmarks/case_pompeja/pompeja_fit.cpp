#include <cstdlib>
// Case study (203) Pompeja of the manual (chapter Case Studies): orbit fit
// with the engine under several weighting choices.
// Usage: pompeja_fit <203.eq1> <203.rwo> <ObsCodes.txt> <mode>
// mode: default | default_nofpr | astdys | astdys_recent | astdys_pure | legacy_rwo
// Build with -I astdyn/examples/basic (example_setup.hpp); needs
// ASTDYN_EPHEMERIS_PATH and ASTDYN_ASTEROID_SPK. noTESS = astdys on 203.rwo
// without the C57 records.
#include "example_setup.hpp"
#include <astdyn/observations/ObservatoryDatabase.hpp>
#include <astdyn/FitProfile.hpp>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
using namespace astdyn;
int main(int argc, char** argv) {
    observations::ObservatoryDatabase::getInstance().loadFromMPCFile(argv[3]);
    AstDynConfig config = examples::full_force_model();
    const std::string mode = argv[4];
    // ASTLIST=1,4,...: these asteroid perturbers instead of sb441-n16.
    if (const char* l = std::getenv("ASTLIST")) {
        auto& list = config.propagator_settings.include_asteroids_list;
        for (const char* p = l; *p;) {
            list.push_back(std::atoi(p));
            while (*p && *p != ',') ++p;
            if (*p) ++p;
        }
        config.propagator_settings.use_default_asteroid_set = false;
    }
    if (mode == "astdys") config.fit_use_rwo_selection = true;
    if (mode == "default_nofpr") config.fit_gaia_fpr = GaiaFprSource::OFF;
    if (mode == "astdys_recent") { config.fit_use_rwo_selection = true; config.fit_obs_years = 30.0; }
    if (mode == "astdys_pure") {
        apply_fit_profile(FitProfile::LEGACY, config);
        config.fit_use_rwo_selection = true;
        config.fit_batch_deweighting = false;
        config.fit_station_floor = false;
        config.fit_jackknife_covariance = false;
    }
    if (mode == "legacy_rwo") { apply_fit_profile(FitProfile::LEGACY, config); config.fit_use_rwo_selection = true; }
    AstDynEngine engine(config);
    const auto start_orbit = examples::read_astdys_orbit(argv[1]);
    engine.set_initial_orbit(start_orbit);
    engine.load_observations(argv[2]);
    const auto t0 = std::chrono::steady_clock::now();
    const auto fit = engine.fit_orbit();
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("profile %s\nconverged %s iterations %d exit '%s'\n", mode.c_str(), fit.converged?"yes":"no", fit.num_iterations, fit.exit_reason.c_str());
    std::printf("observations used %d rejected %d\n", fit.num_observations, fit.num_rejected);
    std::printf("rms_ra %.4f rms_dec %.4f rms_total %.4f arcsec chi2 %.2f dof %d reduced %.4f\n", fit.rms_ra, fit.rms_dec, fit.rms_total_arcsec, fit.chi_squared, fit.degrees_of_freedom, fit.reduced_chi_squared);
    std::printf("fit   a %.10f e %.10f i %.8f Om %.8f om %.8f M %.8f\n", fit.orbit.a.to_au(), fit.orbit.e, fit.orbit.i.to_deg(), fit.orbit.node.to_deg(), fit.orbit.omega.to_deg(), fit.orbit.M.to_deg());
    std::printf("astdys a %.10f e %.10f i %.8f Om %.8f om %.8f M %.8f\n", start_orbit.a.to_au(), start_orbit.e, start_orbit.i.to_deg(), start_orbit.node.to_deg(), start_orbit.omega.to_deg(), start_orbit.M.to_deg());
    const auto p1 = propagation::keplerian_to_cartesian(fit.orbit).to_eigen_au_aud();
    const auto p0 = propagation::keplerian_to_cartesian(start_orbit).to_eigen_au_aud();
    std::printf("position difference fit - astdys at epoch: %.3f km\n", (p1.head<3>()-p0.head<3>()).norm()*constants::AU);
    for (int k=0;k<3;++k) std::printf("sigma_pos[%d] %.4f km\n", k, std::sqrt(fit.covariance(k,k))*constants::AU);
    std::printf("sigma_pos total %.4f km\n", std::sqrt(fit.covariance.topLeftCorner<3,3>().trace())*constants::AU);
    std::printf("fit time %.2f s\n", s);
}
