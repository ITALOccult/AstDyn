/**
 * @file StationWeightTable.hpp
 * @brief Astrometric sigma of each observatory and year, measured on the
 *        residuals of many orbits and updated as new observations arrive.
 */
#ifndef ASTDYN_OBSERVATIONS_STATION_WEIGHT_TABLE_HPP
#define ASTDYN_OBSERVATIONS_STATION_WEIGHT_TABLE_HPP

#include "astdyn/observations/Observation.hpp"

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace astdyn::observations {

/// A station and year with fewer residuals than this borrows the station's
/// all-years value; a station with fewer in all keeps the default sigma.
inline constexpr std::size_t STATION_TABLE_MIN_RESIDUALS = 20;
/// Larger residuals are a wrong identification or a bad orbit, not the
/// station's error: they are left out of the sums.
inline constexpr double STATION_TABLE_MAX_RESIDUAL_ARCSEC = 3.0;

/// The table's RMS times this gives the sigmas the fit uses. The residuals
/// of one night share errors (catalogue zone, timing, reduction) that the
/// RMS of single residuals does not show; 3 was measured on 24 OWC events
/// (track 21 km from JPL's, 79% within 1 sigma; 35 km and 42% with 1).
inline constexpr double STATION_TABLE_DEFAULT_SIGMA_FACTOR = 3.0;

/// The time of an observation read back from the table may differ from the
/// one of its record in the last digits: within this, it was counted.
inline constexpr double STATION_TABLE_SAME_TIME_DAYS = 1.0e-7;

/// Sums of the squared residuals of one station in one year, and of the
/// products of the residuals of the same night (each pair counted twice).
struct ResidualSums {
    std::size_t count = 0;
    double ra_arcsec2 = 0.0;  ///< of alpha*cos(delta)
    double dec_arcsec2 = 0.0;
    std::size_t pair_count = 0;
    double ra_pairs_arcsec2 = 0.0;
    double dec_pairs_arcsec2 = 0.0;
};

/// One O - C residual, arcseconds.
struct ResidualArcsec {
    double ra = 0.0;  ///< of alpha*cos(delta)
    double dec = 0.0;
};

/// Correlation of the residuals of one night, between 0 and 1.
struct StationCorrelations {
    double ra = 0.0;
    double dec = 0.0;
};

/// RMS of the residuals of a station, arcseconds.
struct StationSigmas {
    double ra_arcsec = 0.0;  ///< of alpha*cos(delta)
    double dec_arcsec = 0.0;
};

/** @brief Sums of the residuals of every station and year. */
class StationResidualTable {
public:
    /// Counts one residual of @p station in @p year (O - C, arcseconds).
    void add_residual(const std::string& station, int year, double ra_arcsec,
                      double dec_arcsec);
    /// Counts the residuals of one night of @p station: their squares and
    /// the products of every pair, from which correlations() comes.
    void add_night(const std::string& station, int year,
                   const std::vector<ResidualArcsec>& residuals);
    /// Adds sums counted elsewhere (another table, or a file).
    void add_sums(const std::string& station, int year,
                  const ResidualSums& sums);
    /// Time (MJD UTC) of the last observation of @p object already counted.
    [[nodiscard]] double last_counted_mjd(const std::string& object) const;
    void set_last_counted_mjd(const std::string& object, double mjd_utc);
    [[nodiscard]] std::size_t residual_count() const;

protected:
    std::map<std::pair<std::string, int>, ResidualSums> cells_;
    std::map<std::string, double> last_counted_mjd_;
};

/**
 * @brief Weight table that keeps its sums, so new residuals update it
 *        without the old ones.
 *
 * For every object it remembers the time of the last observation already
 * counted: adding the same file again adds only what is newer.
 */
class StationWeightTable : public StationResidualTable {
public:
    /// The table written by write(); a missing file gives an empty table.
    /// @throws std::runtime_error when the file is not a table of this kind.
    static StationWeightTable read(const std::string& path);
    /// Writes beside @p path and renames, so a failure leaves the old file.
    [[nodiscard]] bool write(const std::string& path) const;

    /// The station's sigmas for @p year, or for all years when that year has
    /// too few residuals; nothing when the station has too few.
    [[nodiscard]] std::optional<StationSigmas> sigmas(
        const std::string& station, int year) const;
    /// Correlation of the residuals of one night of the station, for @p year
    /// or all years as sigmas(); nothing with too few pairs.
    [[nodiscard]] std::optional<StationCorrelations> correlations(
        const std::string& station, int year) const;
    /// Gives each observation without its own covariance the sigmas of its
    /// station and year times @p sigma_factor; returns how many changed.
    std::size_t apply(std::vector<OpticalObservation>& observations,
                      double sigma_factor) const;
};

/// Calendar year (UTC) of an observation time.
int year_of(double mjd_utc);

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_STATION_WEIGHT_TABLE_HPP
