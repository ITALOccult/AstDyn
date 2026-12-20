/**
 * @file StarAnalysis.hpp
 * @brief Everything AstDyn knows about the occulted star at an epoch: its
 * catalogue place, the place the prediction uses with each correction on a
 * row of its own, the apparent diameter and a quality verdict.
 *
 * analyze() is a pure function of the star, the options, the epoch and what
 * a StarDataProvider gives (the Earth and the Sun, the Gaia errors, other
 * catalogues): ioccultcalc --analyze-star and the Python module use the same
 * one, and the corrections are those of the predictions
 * (OccultationStarPlace), so that any difference with another program can be
 * put on one named term.
 */

#ifndef ASTDYN_STAR_STAR_ANALYSIS_HPP
#define ASTDYN_STAR_STAR_ANALYSIS_HPP

#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/star/StarCovariance.hpp"
#include "astdyn/star/StarDataProvider.hpp"
#include "astdyn/star/StarDiameterEstimate.hpp"
#include "astdyn/star/StarOptions.hpp"
#include "astdyn/star/StarQuality.hpp"
#include "astdyn/time/epoch.hpp"

#include <Eigen/Dense>
#include <optional>
#include <string>
#include <vector>

namespace astdyn::star {

/// A star and where it was read: "csv <file>", "Gaia DR3 catalogue",
/// "Gaia DR3 archive".
struct StarRecord {
    catalog::Star star;
    std::string origin;
};

/// When the star is wanted and, for the km figures and the differential
/// deflection, how far the asteroid is (0: no asteroid).
struct AnalysisEpoch {
    time::EpochTDB t;
    double asteroid_distance_au = 0.0;
};

/// Gaia DR3 source, other designations and origin of the data.
struct StarIdentity {
    std::int64_t source_id = 0;
    std::string hipparcos;
    std::string tycho2;
    std::string origin;
};

/// The catalogue parameters at Gaia's epoch J2016.0 and their covariance.
struct CatalogPlace {
    double ra_deg = 0.0;
    double dec_deg = 0.0;
    double parallax_mas = 0.0;
    double pmra_mas_yr = 0.0;
    double pmdec_mas_yr = 0.0;
    std::optional<double> radial_velocity_km_s;
    CatalogCovariance covariance = CatalogCovariance::Zero();
};

/// The ICRS place at the epoch seen from the Earth's centre (proper motion
/// and parallax) and its covariance [mas^2] in (alpha*, delta).
struct PropagatedPlace {
    double ra_deg = 0.0;
    double dec_deg = 0.0;
    std::optional<Eigen::Matrix2d> covariance_mas2;
    /// El-Badry f(G) applied to the covariance (1 when not inflated).
    double inflation_factor = 1.0;
};

/// One correction: how much it moves the star, whether the place uses it.
struct PositionCorrection {
    std::string name;
    double d_ra_cosdec_mas = 0.0;
    double d_dec_mas = 0.0;
    bool is_applied = false;
    std::string reference;
};

/// Right ascension and declination, degrees.
struct SkyPlace {
    double ra_deg = 0.0;
    double dec_deg = 0.0;
};

/// From the catalogue to the place the prediction uses.
struct StarPosition {
    CatalogPlace catalog;
    PropagatedPlace propagated;
    std::vector<PositionCorrection> corrections;
    SkyPlace final_place;
};

/// Another catalogue's place, propagated to the epoch, minus Gaia's [mas].
struct CatalogComparison {
    std::string name;
    double d_ra_cosdec_mas = 0.0;
    double d_dec_mas = 0.0;
    double sigma_mas = 0.0;
};

/// The star seen at the asteroid's distance.
struct EventProjection {
    double distance_au = 0.0;
    double diameter_km = 0.0;
    double diameter_error_km = 0.0;
    /// Semi-major axis of the star's 1-sigma place ellipse.
    double position_sigma_km = 0.0;
};

/// The whole analysis (see the file comment).
struct StarAnalysis {
    StarIdentity identity;
    double epoch_jd_tdb = 0.0;
    StarPosition position;
    DiameterEstimate diameter;
    QualityReport quality;
    std::vector<CatalogComparison> comparisons;
    std::optional<EventProjection> projection;
};

/**
 * @brief The options analyze() uses at @p epoch.
 *
 * Without the asteroid's distance the occult deflection, the star's minus the
 * asteroid's, cannot be given: the star's own (star) is shown instead. The
 * differential deflection throws std::invalid_argument without it.
 */
[[nodiscard]] StarAnalysisOptions options_at(const StarAnalysisOptions& options,
                                             const AnalysisEpoch& epoch);

/**
 * @brief Analyses @p record at @p epoch with @p options.
 *
 * Without the Earth's position (no ephemeris) the place is barycentric and
 * no correction is computed. The options used are options_at().
 */
[[nodiscard]] StarAnalysis analyze(const StarRecord& record,
                                   const StarAnalysisOptions& options,
                                   const AnalysisEpoch& epoch,
                                   const StarDataProvider& provider);

}  // namespace astdyn::star

#endif  // ASTDYN_STAR_STAR_ANALYSIS_HPP
