#pragma once
/// Pieces of star::analyze (internal).

#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/star/StarAnalysis.hpp"

namespace astdyn::star::parts {

using astrometry::SkyCoord;

/// What every correction of the place needs.
struct CorrectionContext {
    const catalog::Star& star;
    const AnalysisEpoch& epoch;
    const ObserverGeometry& geometry;
    const StarAnalysisOptions& options;
};

/// Julian years from Gaia DR3's epoch J2016.0 to @p t.
[[nodiscard]] double years_since_gaia_epoch(time::EpochTDB t);

/// Degrees of @p sky.
[[nodiscard]] SkyPlace place_of(const SkyCoord<core::GCRF>& sky);

/// (to - from) in mas, alpha* and delta.
[[nodiscard]] Eigen::Vector2d offset_mas(const SkyPlace& from,
                                         const SkyPlace& to);

/// The place with the corrections @p options ask for (as the prediction).
[[nodiscard]] SkyPlace corrected(const SkyCoord<core::GCRF>& sky,
                                 const CorrectionContext& context,
                                 const StarAnalysisOptions& options);

/// One row per correction: light deflection, Gaia frame rotation, and the
/// perspective acceleration (shown, never applied).
[[nodiscard]] std::vector<PositionCorrection> correction_rows(
    const SkyCoord<core::GCRF>& sky, const CorrectionContext& context);

/// The place at the epoch and its covariance (possibly inflated).
[[nodiscard]] PropagatedPlace propagated_place(
    const catalog::Star& star, const AnalysisEpoch& epoch,
    const std::optional<ObserverGeometry>& geometry,
    const StarAnalysisOptions& options);

/// Each reference star propagated to @p epoch_jyear minus Gaia's
/// barycentric place at the same epoch.
[[nodiscard]] std::vector<CatalogComparison> catalogue_differences(
    const std::vector<ReferenceStar>& references, const SkyPlace& gaia,
    double epoch_jyear);

/// The star's diameter and place error in km at the asteroid.
[[nodiscard]] std::optional<EventProjection> projection_at(
    const StarAnalysis& analysis, double distance_au);

}  // namespace astdyn::star::parts
