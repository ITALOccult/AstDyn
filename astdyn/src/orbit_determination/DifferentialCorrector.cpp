/**
 * @file DifferentialCorrector.cpp
 * @brief Settings of the differential corrector read from a configuration.
 *
 * The corrector itself is a template and lives in the header (explicit
 * instantiation here failed to link on macOS arm64).
 */

#include "astdyn/orbit_determination/DifferentialCorrectorSettings.hpp"

namespace astdyn::orbit_determination {

namespace {

void read_outlier_keys(const core::IOCConfig& cfg,
                       DifferentialCorrectorSettings& s) {
    s.outlier_sigma =
        cfg.get<double>("diffcorr.outlier_sigma", s.outlier_sigma);
    s.outlier_max_sigma =
        cfg.get<double>("diffcorr.outlier_max_sigma", s.outlier_max_sigma);
    s.outlier_min_sigma =
        cfg.get<double>("diffcorr.outlier_min_sigma", s.outlier_min_sigma);
    s.outlier_ramp_steps =
        cfg.get<int>("diffcorr.outlier_ramp_steps", s.outlier_ramp_steps);
    s.reject_outliers =
        cfg.get<bool>("diffcorr.reject_outliers", s.reject_outliers);
}

void read_iteration_keys(const core::IOCConfig& cfg,
                         DifferentialCorrectorSettings& s) {
    s.max_iterations = cfg.get<int>("diffcorr.max_iter", s.max_iterations);
    s.rms_tolerance_arcsec = cfg.get<double>("diffcorr.rms_tolerance_arcsec",
                                             s.rms_tolerance_arcsec);
    s.compute_covariance =
        cfg.get<bool>("diffcorr.compute_covariance", s.compute_covariance);
    s.use_line_search =
        cfg.get<bool>("diffcorr.use_line_search", s.use_line_search);
    s.check_energy_barrier =
        cfg.get<bool>("diffcorr.check_energy_barrier", s.check_energy_barrier);
    s.energy_barrier_fraction = cfg.get<double>(
        "diffcorr.energy_barrier_fraction", s.energy_barrier_fraction);
    s.verbose = cfg.get<bool>("diffcorr.verbose", s.verbose);
}

}  // namespace

DifferentialCorrectorSettings DifferentialCorrectorSettings::from_config(
    const core::IOCConfig& cfg) {
    DifferentialCorrectorSettings s;
    read_iteration_keys(cfg, s);
    read_outlier_keys(cfg, s);
    return s;
}

}  // namespace astdyn::orbit_determination
