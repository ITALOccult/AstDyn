/**
 * @file StationWeightTable.cpp
 * @brief Sums of the residuals per station and year, and the sigmas from them.
 */
#include "astdyn/observations/StationWeightTable.hpp"

#include <algorithm>
#include <cmath>

#include "astdyn/observations/NightWeightingConstants.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::observations {

namespace {

using Cells = std::map<std::pair<std::string, int>, ResidualSums>;

void accumulate(ResidualSums& total, const ResidualSums& more) {
    total.count += more.count;
    total.ra_arcsec2 += more.ra_arcsec2;
    total.dec_arcsec2 += more.dec_arcsec2;
    total.pair_count += more.pair_count;
    total.ra_pairs_arcsec2 += more.ra_pairs_arcsec2;
    total.dec_pairs_arcsec2 += more.dec_pairs_arcsec2;
}

bool is_outlier(const ResidualArcsec& residual) {
    return std::abs(residual.ra) > STATION_TABLE_MAX_RESIDUAL_ARCSEC ||
           std::abs(residual.dec) > STATION_TABLE_MAX_RESIDUAL_ARCSEC;
}

/// Squares and pair products of one night: sum over i != j of r_i r_j is
/// (sum r)^2 - sum r^2.
ResidualSums night_sums(const std::vector<ResidualArcsec>& residuals) {
    ResidualSums sums;
    ResidualArcsec total;
    for (const auto& residual : residuals) {
        if (is_outlier(residual)) continue;
        accumulate(sums, {1, residual.ra * residual.ra,
                          residual.dec * residual.dec});
        total.ra += residual.ra;
        total.dec += residual.dec;
    }
    sums.pair_count = sums.count == 0 ? 0 : sums.count * (sums.count - 1);
    sums.ra_pairs_arcsec2 = total.ra * total.ra - sums.ra_arcsec2;
    sums.dec_pairs_arcsec2 = total.dec * total.dec - sums.dec_arcsec2;
    return sums;
}

std::optional<StationSigmas> sigmas_of(const ResidualSums& sums) {
    if (sums.count < STATION_TABLE_MIN_RESIDUALS) return std::nullopt;
    const double count = static_cast<double>(sums.count);
    return StationSigmas{std::sqrt(sums.ra_arcsec2 / count),
                         std::sqrt(sums.dec_arcsec2 / count)};
}

double correlation_of(double pairs_sum, double squares_sum,
                      const ResidualSums& sums) {
    const double variance = squares_sum / static_cast<double>(sums.count);
    if (!(variance > 0.0)) return 0.0;
    const double covariance =
        pairs_sum / static_cast<double>(sums.pair_count);
    return std::clamp(covariance / variance, 0.0, 1.0);
}

std::optional<StationCorrelations> correlations_of(const ResidualSums& sums) {
    if (sums.pair_count < night_weighting::MIN_PAIRS) return std::nullopt;
    return StationCorrelations{
        correlation_of(sums.ra_pairs_arcsec2, sums.ra_arcsec2, sums),
        correlation_of(sums.dec_pairs_arcsec2, sums.dec_arcsec2, sums)};
}

/// Sums of all the years of @p station.
ResidualSums all_years_of(const Cells& cells, const std::string& station) {
    ResidualSums all_years;
    for (const auto& [key, sums] : cells)
        if (key.first == station) accumulate(all_years, sums);
    return all_years;
}

/// @p estimate of the station's year, or of all its years when the year
/// gives none.
template <typename Estimate>
auto of_year_or_all(const Cells& cells, const std::string& station, int year,
                    Estimate estimate) {
    const auto cell = cells.find({station, year});
    if (cell != cells.end())
        if (const auto of_year = estimate(cell->second)) return of_year;
    return estimate(all_years_of(cells, station));
}

}  // namespace

int year_of(double mjd_utc) {
    return std::get<0>(time::mjd_to_calendar(mjd_utc));
}

void StationResidualTable::add_residual(const std::string& station, int year,
                                        double ra_arcsec, double dec_arcsec) {
    if (is_outlier({ra_arcsec, dec_arcsec})) return;
    accumulate(cells_[{station, year}],
               {1, ra_arcsec * ra_arcsec, dec_arcsec * dec_arcsec});
}

void StationResidualTable::add_night(
    const std::string& station, int year,
    const std::vector<ResidualArcsec>& residuals) {
    accumulate(cells_[{station, year}], night_sums(residuals));
}

void StationResidualTable::add_sums(const std::string& station, int year,
                                    const ResidualSums& sums) {
    accumulate(cells_[{station, year}], sums);
}

double StationResidualTable::last_counted_mjd(const std::string& object) const {
    const auto it = last_counted_mjd_.find(object);
    return it == last_counted_mjd_.end() ? 0.0 : it->second;
}

void StationResidualTable::set_last_counted_mjd(const std::string& object,
                                                double mjd_utc) {
    last_counted_mjd_[object] = mjd_utc;
}

std::optional<StationSigmas> StationWeightTable::sigmas(
    const std::string& station, int year) const {
    return of_year_or_all(cells_, station, year, sigmas_of);
}

std::optional<StationCorrelations> StationWeightTable::correlations(
    const std::string& station, int year) const {
    return of_year_or_all(cells_, station, year, correlations_of);
}

std::size_t StationWeightTable::apply(
    std::vector<OpticalObservation>& observations, double sigma_factor) const {
    std::size_t applied = 0;
    for (auto& obs : observations) {
        if (obs.radec_covariance_arcsec2) continue;
        const auto found =
            sigmas(obs.observatory_code, year_of(obs.time.mjd()));
        if (!found) continue;
        obs.sigma_ra = astrometry::Angle::from_arcsec(sigma_factor *
                                                   found->ra_arcsec);
        obs.sigma_dec = astrometry::Angle::from_arcsec(sigma_factor *
                                                    found->dec_arcsec);
        ++applied;
    }
    return applied;
}

std::size_t StationResidualTable::residual_count() const {
    std::size_t count = 0;
    for (const auto& [key, sums] : cells_) count += sums.count;
    return count;
}

}  // namespace astdyn::observations
