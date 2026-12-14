/**
 * @file ReportedUncertainties.cpp
 * @brief ADES uncertainties, their file next to the .mpc and their matching.
 */
#include "astdyn/observations/ReportedUncertainties.hpp"
#include "ReportedUncertaintiesConstants.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>

namespace astdyn::observations {

namespace {

/// Times of one station's reports, in order, with their sigmas.
using StationReports = std::vector<const ReportedUncertainty*>;

std::map<std::string, StationReports> reports_by_station(
    const std::vector<ReportedUncertainty>& uncertainties) {
    std::map<std::string, StationReports> by_station;
    for (const auto& report : uncertainties)
        by_station[report.station].push_back(&report);
    for (auto& [station, reports] : by_station)
        std::ranges::sort(reports, {}, &ReportedUncertainty::mjd_utc);
    return by_station;
}

/// The report of @p reports nearest to @p mjd_utc, if close enough.
const ReportedUncertainty* report_at(const StationReports& reports,
                                     double mjd_utc) {
    const auto after = std::ranges::lower_bound(
        reports, mjd_utc, {}, &ReportedUncertainty::mjd_utc);
    const ReportedUncertainty* nearest = nullptr;
    double nearest_days = REPORTED_UNCERTAINTY_MATCH_DAYS;
    const auto consider = [&](const ReportedUncertainty* report) {
        const double days = std::abs(report->mjd_utc - mjd_utc);
        if (days > nearest_days) return;
        nearest = report;
        nearest_days = days;
    };
    if (after != reports.end()) consider(*after);
    if (after != reports.begin()) consider(*(after - 1));
    return nearest;
}

}  // namespace

std::string reported_uncertainties_path(const std::string& observations_path) {
    return std::filesystem::path(observations_path)
        .replace_extension(".rms")
        .string();
}

std::string format_reported_uncertainties(
    const std::vector<ReportedUncertainty>& uncertainties) {
    std::ostringstream text;
    text << std::fixed;
    for (const auto& report : uncertainties)
        text << std::setprecision(reported::MJD_DECIMALS) << report.mjd_utc
             << ' ' << report.station << ' '
             << std::setprecision(reported::ARCSEC_DECIMALS)
             << report.rms_ra_arcsec << ' ' << report.rms_dec_arcsec << '\n';
    return text.str();
}

std::vector<ReportedUncertainty> read_reported_uncertainties(
    const std::string& path) {
    std::ifstream file(path);
    std::vector<ReportedUncertainty> uncertainties;
    for (std::string line; std::getline(file, line);) {
        std::istringstream fields(line);
        ReportedUncertainty report;
        if (fields >> report.mjd_utc >> report.station >>
            report.rms_ra_arcsec >> report.rms_dec_arcsec)
            uncertainties.push_back(report);
    }
    return uncertainties;
}

std::size_t apply_reported_uncertainties(
    std::vector<OpticalObservation>& observations,
    const std::vector<ReportedUncertainty>& uncertainties) {
    const auto by_station = reports_by_station(uncertainties);
    std::size_t applied = 0;
    for (auto& obs : observations) {
        const auto station = by_station.find(obs.observatory_code);
        if (station == by_station.end() || obs.radec_covariance_arcsec2)
            continue;
        const auto* report = report_at(station->second, obs.time.mjd());
        if (report == nullptr) continue;
        obs.sigma_ra = astrometry::Angle::from_arcsec(std::max(
            report->rms_ra_arcsec, REPORTED_UNCERTAINTY_FLOOR_ARCSEC));
        obs.sigma_dec = astrometry::Angle::from_arcsec(std::max(
            report->rms_dec_arcsec, REPORTED_UNCERTAINTY_FLOOR_ARCSEC));
        ++applied;
    }
    return applied;
}

}  // namespace astdyn::observations
