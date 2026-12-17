/**
 * @file CatalogDebiasing.hpp
 * @brief Star catalogue debiasing of JPL (Eggl et al. 2020, Icarus 339).
 *
 * AstDyS debiases with FCCT14 (Farnocchia et al. 2015), published in the
 * "Bias" columns of the .rwo; JPL with the maps of Eggl et al. (2020):
 * position and proper motion offsets of 26 catalogues from Gaia DR2 on a
 * HEALPix grid (bias.dat of ssd.jpl.nasa.gov/ftp/ssd/debias/
 * debias_2018.tgz). With JPL's own observations our tracks stay up to
 * 67 km (median 28) from JPL's on the five cases of Hristo, so the
 * treatment of the observations, not the data, makes the difference; on
 * 15 events this debiasing alone brought the median from 19.6 to 16.4 km.
 */
#ifndef ASTDYN_OBSERVATIONS_CATALOG_DEBIASING_HPP
#define ASTDYN_OBSERVATIONS_CATALOG_DEBIASING_HPP

#include <optional>
#include <string>
#include <vector>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations {

/// Correction of one observation, RA*cos(Dec) and Dec [arcsec].
struct CatalogCorrection {
    double ra_arcsec = 0.0;
    double dec_arcsec = 0.0;
};

/// Adds back the catalogue bias the observation's source subtracted (FCCT14
/// in the .rwo) and clears it: the position as measured.
void restore_catalog_bias(OpticalObservation& obs);

/// The maps of bias.dat: for each catalogue letter and pixel, offsets at
/// J2000 [arcsec] and their drift [mas/yr].
class JplCatalogDebiasing {
public:
    /// @throws std::runtime_error when @p path cannot be read or is not a
    ///         bias.dat table.
    static JplCatalogDebiasing read(const std::string& path);

    /// The table of @p path, read once.
    static const JplCatalogDebiasing& cached(const std::string& path);

    /// Correction of an observation of catalogue @p letter at @p ra_rad,
    /// @p dec_rad and @p mjd; none for catalogues not in the table.
    std::optional<CatalogCorrection> correction(char letter, double ra_rad,
                                                double dec_rad,
                                                double mjd) const;

    /// Replaces the catalogue debiasing of every observation with this one:
    /// the FCCT14 bias of the .rwo is added back, this one subtracted.
    /// @return the number of observations debiased by this table.
    int debias(std::vector<OpticalObservation>& observations) const;

private:
    /// @throws std::runtime_error when the size does not match the header.
    void verify(const std::string& path) const;

    std::string letters_;
    int nside_ = 0;
    std::vector<float> values_;
};

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_CATALOG_DEBIASING_HPP
