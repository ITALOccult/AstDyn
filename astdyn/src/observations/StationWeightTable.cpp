/**
 * @file StationWeightTable.cpp
 * @brief Sums of the residuals per station and year, and the sigmas from them.
 */
#include "astdyn/observations/StationWeightTable.hpp"

#include <cmath>

#include "astdyn/time/TimeScale.hpp"

namespace astdyn::observations {

namespace {

void accumulate(ResidualSums& total, const ResidualSums& more) {
    total.count += more.count;
    total.ra_arcsec2 += more.ra_arcsec2;
    total.dec_arcsec2 += more.dec_arcsec2;
}

std::optional<StationSigmas> sigmas_of(const ResidualSums& sums) {
    if (sums.count < STATION_TABLE_MIN_RESIDUALS) return std::nullopt;
    const double count = static_cast<double>(sums.count);
    return StationSigmas{std::sqrt(sums.ra_arcsec2 / count),
                         std::sqrt(sums.dec_arcsec2 / count)};
}

}  // namespace

int year_of(double mjd_utc) {
    return std::get<0>(time::mjd_to_calendar(mjd_utc));
}

void StationWeightTable::add_residual(const std::string& station, int year,
                                      double ra_arcsec, double dec_arcsec) {
    const bool is_outlier =
        std::abs(ra_arcsec) > STATION_TABLE_MAX_RESIDUAL_ARCSEC ||
        std::abs(dec_arcsec) > STATION_TABLE_MAX_RESIDUAL_ARCSEC;
    if (is_outlier) return;
    accumulate(cells_[{station, year}],
               {1, ra_arcsec * ra_arcsec, dec_arcsec * dec_arcsec});
}

void StationWeightTable::add_sums(const std::string& station, int year,
                                  const ResidualSums& sums) {
    accumulate(cells_[{station, year}], sums);
}

double StationWeightTable::last_counted_mjd(const std::string& object) const {
    const auto it = last_counted_mjd_.find(object);
    return it == last_counted_mjd_.end() ? 0.0 : it->second;
}

void StationWeightTable::set_last_counted_mjd(const std::string& object,
                                              double mjd_utc) {
    last_counted_mjd_[object] = mjd_utc;
}

std::optional<StationSigmas> StationWeightTable::sigmas(
    const std::string& station, int year) const {
    const auto cell = cells_.find({station, year});
    if (cell != cells_.end())
        if (const auto of_year = sigmas_of(cell->second)) return of_year;
    ResidualSums all_years;
    for (const auto& [key, sums] : cells_)
        if (key.first == station) accumulate(all_years, sums);
    return sigmas_of(all_years);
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

std::size_t StationWeightTable::residual_count() const {
    std::size_t count = 0;
    for (const auto& [key, sums] : cells_) count += sums.count;
    return count;
}

}  // namespace astdyn::observations
