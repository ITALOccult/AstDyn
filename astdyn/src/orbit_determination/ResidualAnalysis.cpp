/**
 * @file ResidualAnalysis.cpp
 * @brief Analysis of orbit residuals (O-C).
 */

#include "astdyn/orbit_determination/ResidualAnalysis.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"
#include "astdyn/time/TimeScale.hpp"
#include "ResidualAnalysisFormat.hpp"
#include <iomanip>
#include <optional>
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

/// Line of sight from the observer @p observer_m to the asteroid at
/// @p asteroid_m, and its residual against the observed position.
ArcsecResidual residual_arcsec(const observations::OpticalObservation& o,
                               const Eigen::Vector3d& asteroid_m,
                               const Eigen::Vector3d& observer_m) {
    Eigen::Vector3d rho_vec = asteroid_m - observer_m;

    double rho = rho_vec.norm();
    double ra_calc = std::atan2(rho_vec.y(), rho_vec.x());
    double dec_calc =
        std::asin(std::max(-1.0, std::min(1.0, rho_vec.z() / rho)));

    double d_ra = o.ra.to_rad() - ra_calc;
    while (d_ra > constants::PI) d_ra -= constants::TWO_PI;
    while (d_ra < -constants::PI) d_ra += constants::TWO_PI;
    double d_dec = o.dec.to_rad() - dec_calc;

    return {d_ra * std::cos(dec_calc) * constants::RAD_TO_ARCSEC,
            d_dec * constants::RAD_TO_ARCSEC};
}

/// The engines that compute a residual.
struct ResidualEngines {
    propagation::Propagator& propagator;
    ResidualCalculator<core::GCRF>& calculator;
};

/// Residual of observation @p o at @p t_obs, or nothing without the observer
/// position.
std::optional<ArcsecResidual> observation_residual(
    const physics::CartesianStateTyped<core::GCRF>& state,
    const observations::OpticalObservation& o, time::EpochTDB t_obs,
    const ResidualEngines& engines) {
    auto state_at_t = engines.propagator.propagate_cartesian(state, t_obs);
    auto obs_pos_opt = engines.calculator.get_observer_position(o);
    if (!obs_pos_opt) return std::nullopt;
    return residual_arcsec(o, state_at_t.position.to_eigen_si(),
                           obs_pos_opt->to_eigen_si());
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
    summary.rms_ra = std::sqrt(sum_sq_ra / count);
    summary.rms_dec = std::sqrt(sum_sq_dec / count);
    summary.rms_total = std::sqrt((sum_sq_ra + sum_sq_dec) / (2.0 * count));
    return summary;
}

OrbitValidationSummary empty_summary() {
    OrbitValidationSummary summary;
    summary.rms_ra = 0.0;
    summary.rms_dec = 0.0;
    summary.rms_total = 0.0;
    summary.report_text = "No observations to analyze.";
    return summary;
}

}  // namespace

OrbitValidationSummary ResidualAnalysis::analyze_orbit(
    const physics::CartesianStateTyped<core::GCRF>& state,
    const std::vector<observations::OpticalObservation>& obs,
    std::shared_ptr<propagation::Propagator> propagator) {
    if (obs.empty()) return empty_summary();
    std::stringstream ss = report_header();
    double sum_sq_ra = 0.0, sum_sq_dec = 0.0;
    ResidualCalculator<core::GCRF> residual_calc(propagator->get_ephemeris(),
                                                 propagator);
    for (size_t i = 0; i < obs.size(); ++i) {
        time::EpochTDB t_obs = time::to_tdb(obs[i].time);
        const auto r = observation_residual(state, obs[i], t_obs,
                                            {*propagator, residual_calc});
        if (!r) continue;
        write_row(ss, i, t_obs.mjd(), *r);
        sum_sq_ra += r->ra * r->ra;
        sum_sq_dec += r->dec * r->dec;
    }
    OrbitValidationSummary summary =
        rms_summary(sum_sq_ra, sum_sq_dec, obs.size());
    write_footer(ss, summary);
    summary.report_text = ss.str();
    return summary;
}

}  // namespace astdyn::orbit_determination
