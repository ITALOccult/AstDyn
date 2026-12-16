/**
 * @file TessSectorBias.hpp
 * @brief Bias common to all the asteroids observed in one TESS sector.
 *
 * The O-C of the TESS astrometry (station C57) against AstDyS orbits of
 * several hundred numbered asteroids share, in some sectors, a bias of
 * 0.15-0.35" (mostly in declination, with the sign of the hemisphere of
 * the first two years). The table holds it per sector, zero where it is
 * not beyond 3 standard errors; the larger bias of each asteroid of its
 * own is not in it and is left to the weights.
 */
#ifndef ASTDYN_OBSERVATIONS_TESS_SECTOR_BIAS_HPP
#define ASTDYN_OBSERVATIONS_TESS_SECTOR_BIAS_HPP

#include <optional>
#include <string>
#include <vector>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations {

/// Station code of TESS.
inline constexpr const char* TESS_STATION_CODE = "C57";

/// Bias of one sector, in RA*cos(Dec) and Dec [arcsec].
struct TessSectorBias {
    double start_mjd_utc = 0.0;
    double end_mjd_utc = 0.0;
    double ra_arcsec = 0.0;
    double dec_arcsec = 0.0;
};

/// The sector biases read from a CSV table (sector, start and end MJD UTC,
/// bias RA, bias Dec, ...: one header line).
class TessSectorBiasTable {
public:
    /// @throws std::runtime_error when @p path cannot be read.
    static TessSectorBiasTable read(const std::string& path);

    /// The bias of the sector that contains @p mjd_utc.
    std::optional<TessSectorBias> at(double mjd_utc) const;

    /// Subtracts the bias of its sector from every TESS observation.
    /// @return the number of observations corrected.
    int remove_from(std::vector<OpticalObservation>& observations) const;

private:
    std::vector<TessSectorBias> sectors_;
};

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_TESS_SECTOR_BIAS_HPP
