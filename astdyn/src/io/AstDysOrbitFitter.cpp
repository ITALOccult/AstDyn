/**
 * @file AstDysOrbitFitter.cpp
 * @brief Orbit fit of AstDyS observations and elements with AstDynEngine.
 */

#include <astdyn/io/AstDysOrbitFitter.hpp>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include "AstDysConstants.hpp"
#include "AstDysDownload.hpp"
#include "AstDysFiles.hpp"

namespace astdyn::io {
namespace {

using Elements = physics::KeplerianStateTyped<core::ECLIPJ2000>;

/// What the differential corrections start from.
struct FitInputs {
    const std::vector<observations::OpticalObservation>& observations;
    const Elements& initial_elements;
    const std::optional<AstDynConfig>& config;
    bool is_verbose;
};

void require_fit_inputs(
    const std::vector<observations::OpticalObservation>& observations,
    const std::optional<Elements>& initial_elements) {
    if (observations.empty()) {
        throw std::runtime_error("No observations loaded");
    }
    if (!initial_elements.has_value()) {
        throw std::runtime_error("No initial orbital elements provided");
    }
}

void print_fit_start(size_t observation_count, const Elements& initial) {
    std::cout << "\n=== Starting Orbit Fit ===\n";
    std::cout << "Observations: " << observation_count << "\n";
    std::cout << "Initial epoch: MJD " << initial.epoch.mjd() << " MJD TDB\n";
    std::cout << "Initial a: " << initial.a.to_au() << " AU\n\n";
}

AstDysFitResult result_of(const OrbitDeterminationResult& fit) {
    AstDysFitResult result;
    result.fitted_orbit = fit.orbit;
    result.object_name = "Unknown Object";
    result.converged = fit.converged;
    result.num_iterations = fit.num_iterations;
    result.rms_ra = fit.rms_ra;
    result.rms_dec = fit.rms_dec;
    result.chi_squared = fit.chi_squared;
    result.num_observations_used = fit.num_observations;
    result.num_outliers = fit.num_rejected;
    return result;
}

AstDysFitResult run_differential_correction(const FitInputs& inputs) {
    AstDynEngine engine;
    if (inputs.config.has_value()) engine.set_config(*inputs.config);
    engine.set_verbose(inputs.is_verbose);
    for (const auto& observation : inputs.observations) {
        engine.add_observation(observation);
    }
    engine.set_initial_orbit(inputs.initial_elements);
    return result_of(engine.fit_orbit());
}

void compare_with_reference(AstDysFitResult& result,
                            const Elements& reference) {
    result.reference_orbit = reference;
    // constants::AU is in km.
    const double da_km =
        (result.fitted_orbit.a.to_au() - reference.a.to_au()) * constants::AU;
    const double di_deg =
        (result.fitted_orbit.i.to_rad() - reference.i.to_rad()) *
        constants::HALF_TURN_DEG / constants::PI;
    result.delta_a_km = da_km;
    result.delta_e = result.fitted_orbit.e - reference.e;
    result.delta_i_arcsec = di_deg * astdys::ARCSEC_PER_DEG;
}

void print_comparison(const AstDysFitResult& result) {
    std::cout << "\n=== Comparison with Reference ===\n";
    std::cout << "Δa = " << *result.delta_a_km << " km\n";
    std::cout << "Δe = " << std::scientific << *result.delta_e << std::fixed
              << "\n";
    std::cout << "Δi = " << *result.delta_i_arcsec << " arcsec\n";
}

void print_fit_summary(const AstDysFitResult& result) {
    std::cout << "\n=== Fit Complete ===\n";
    std::cout << "Converged: " << (result.converged ? "YES" : "NO") << "\n";
    std::cout << "RMS RA: " << result.rms_ra << " arcsec\n";
    std::cout << "RMS Dec: " << result.rms_dec << " arcsec\n";
    std::cout << "Observations used: " << result.num_observations_used << " / "
              << result.num_observations_loaded << "\n";
}

}  // namespace

AstDysOrbitFitter::AstDysOrbitFitter() : verbose_(false) {}

void AstDysOrbitFitter::set_observations_file(const std::string& filename,
                                              const std::string& format) {
    const std::string actual = astdys::resolved_format(filename, format);
    observations_ = astdys::read_observations(filename, actual);
    if (verbose_) {
        std::cout << "Loaded " << observations_.size() << " observations from "
                  << filename << " (format: " << actual << ")\n";
    }
}

void AstDysOrbitFitter::set_observations(
    const std::vector<observations::OpticalObservation>& observations) {
    observations_ = observations;
    if (verbose_) {
        std::cout << "Set " << observations_.size()
                  << " observations directly\n";
    }
}

void AstDysOrbitFitter::set_elements_file(const std::string& filename,
                                          const std::string& format) {
    const std::string actual = astdys::resolved_format(filename, format);
    initial_elements_ = astdys::read_elements(filename, actual);
    if (verbose_) {
        std::cout << "Loaded orbital elements from " << filename
                  << " (format: " << actual << ")\n";
    }
}

void AstDysOrbitFitter::set_elements(const Elements& elements) {
    initial_elements_ = elements;
    if (verbose_) {
        std::cout << "Set orbital elements directly\n";
    }
}

void AstDysOrbitFitter::set_config_file(const std::string& filename) {
    auto file = astdys::open_config(filename);
    // A file that cannot be parsed leaves the default configuration.
    config_ = AstDynConfig();
    astdys::read_fit_config(file, filename, *config_);
    if (verbose_) {
        std::cout << "Loaded configuration from " << filename << "\n";
    }
}

void AstDysOrbitFitter::set_reference_orbit(const Elements& elements) {
    reference_orbit_ = elements;
}

AstDysFitResult AstDysOrbitFitter::fit() {
    require_fit_inputs(observations_, initial_elements_);
    if (verbose_) print_fit_start(observations_.size(), *initial_elements_);
    AstDysFitResult result = run_differential_correction(
        {observations_, *initial_elements_, config_, verbose_});
    result.num_observations_loaded = observations_.size();
    if (reference_orbit_.has_value()) {
        compare_with_reference(result, *reference_orbit_);
        if (verbose_) print_comparison(result);
    }
    if (verbose_) print_fit_summary(result);
    return result;
}

AstDysFitResult AstDysOrbitFitter::fit_from_astdys(
    const std::string& object_name, const std::string& download_dir) {
    const auto files = astdys::download_numbered(object_name, download_dir);
    AstDysOrbitFitter instance;
    instance.set_observations_file(files.observations_path, "rwo");
    instance.set_elements_file(files.elements_path, "oel");
    return instance.fit();
}

}  // namespace astdyn::io
