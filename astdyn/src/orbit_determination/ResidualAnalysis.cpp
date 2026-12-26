/**
 * @file ResidualAnalysis.cpp
 * @brief Analysis of orbit residuals (O-C).
 */

#include "astdyn/orbit_determination/ResidualAnalysis.hpp"
#include "astdyn/GaiaTargetDiameter.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"
#include "astdyn/time/TimeScale.hpp"
#include "ResidualAnalysisFormat.hpp"
#include <iomanip>
#include <sstream>
#include <cmath>

namespace astdyn::orbit_determination {

namespace {

using namespace residual_report;

/// Residual of one observation, projected RA and Dec [arcsec].
struct ArcsecResidual {
    double ra;
    double dec;
};

ArcsecResidual arcsec_of(const ObservationResidual& residual) {
    return {residual.residual_ra.to_arcsec(),
            residual.residual_dec.to_arcsec()};
}

void write_row(std::stringstream& ss, std::size_t index, double mjd,
               const ArcsecResidual& r) {
    ss << std::setw(INDEX_WIDTH) << index << "  " << mjd << "  "
       << std::setw(RESIDUAL_WIDTH) << r.ra << "  " << std::setw(RESIDUAL_WIDTH)
       << r.dec << "\n";
}

std::stringstream report_header() {
    std::stringstream ss;
    ss << "--- Residual Analysis Report ---\n";
    ss << std::fixed << std::setprecision(DECIMALS);
    ss << "Observation          Time (TDB)    dRA (\")    dDec (\")\n";
    ss << "---------------------------------------------------------\n";
    return ss;
}

void write_footer(std::stringstream& ss, const OrbitValidationSummary& s) {
    ss << "---------------------------------------------------------\n";
    ss << "RMS RA (proj):  " << s.rms_ra << " \"\n";
    ss << "RMS Dec:        " << s.rms_dec << " \"\n";
    ss << "RMS Total:      " << s.rms_total << " \"\n";
}

OrbitValidationSummary rms_summary(double sum_sq_ra, double sum_sq_dec,
                                   std::size_t count) {
    OrbitValidationSummary summary;
    summary.num_observations = static_cast<int>(count);
    summary.mean_pos_error_km = NO_TRUTH_KM;
    if (count == 0) {
        summary.rms_ra = summary.rms_dec = summary.rms_total = 0.0;
        return summary;
    }
    summary.rms_ra = std::sqrt(sum_sq_ra / count);
    summary.rms_dec = std::sqrt(sum_sq_dec / count);
    summary.rms_total = std::sqrt((sum_sq_ra + sum_sq_dec) / (2.0 * count));
    return summary;
}

OrbitValidationSummary empty_summary() {
    OrbitValidationSummary summary = rms_summary(0.0, 0.0, 0);
    summary.report_text = "No observations to analyze.";
    return summary;
}

/// Writes a row for each residual and returns their RMS.
OrbitValidationSummary write_rows(
    std::stringstream& ss, const std::vector<ObservationResidual>& residuals) {
    double sum_sq_ra = 0.0, sum_sq_dec = 0.0;
    for (std::size_t i = 0; i < residuals.size(); ++i) {
        const ArcsecResidual r = arcsec_of(residuals[i]);
        write_row(ss, i, time::to_tdb(residuals[i].time).mjd(), r);
        sum_sq_ra += r.ra * r.ra;
        sum_sq_dec += r.dec * r.dec;
    }
    return rms_summary(sum_sq_ra, sum_sq_dec, residuals.size());
}

/// Computes the places as the fit with @p config does.
ResidualCalculator<core::GCRF> calculator_for(
    const std::shared_ptr<propagation::Propagator>& propagator,
    const AstDynConfig& config,
    const std::vector<observations::OpticalObservation>& obs) {
    ResidualCalculator<core::GCRF> calculator(propagator->get_ephemeris(),
                                              propagator);
    calculator.set_gaia_light_deflection(
        core::Switch{config.fit_gaia_light_deflection});
    calculator.set_gaia_photocentre_radius(
        gaia_photocentre_radius_m(config, obs));
    return calculator;
}

}  // namespace

// The residuals are those of the fit (ResidualCalculator, with light
// time). Up to 4.2.1 this report used the geometric direction at the
// observation epoch: RMS 12.3" instead of 0.27" in RA on 90 observations
// of (820987) 2015 BK290.
OrbitValidationSummary ResidualAnalysis::analyze_orbit(
    const physics::CartesianStateTyped<core::GCRF>& state,
    const std::vector<observations::OpticalObservation>& obs,
    std::shared_ptr<propagation::Propagator> propagator,
    const AstDynConfig& config) {
    if (obs.empty()) return empty_summary();
    std::stringstream ss = report_header();
    const auto residuals = calculator_for(propagator, config, obs)
                               .compute_residuals(obs, state);
    OrbitValidationSummary summary = write_rows(ss, residuals);
    write_footer(ss, summary);
    summary.report_text = ss.str();
    return summary;
}

}  // namespace astdyn::orbit_determination
