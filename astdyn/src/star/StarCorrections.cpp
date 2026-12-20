#include "../astrometry/OccultationStarPlace.hpp"
#include "StarAnalysisParts.hpp"

#include "astdyn/core/Constants.hpp"
#include "astdyn/star/StarAnalysisConstants.hpp"

#include <cmath>

namespace astdyn::star::parts {
namespace {

PositionCorrection row(const std::string& name, const Eigen::Vector2d& d,
                       const std::string& reference) {
    return {name, d.x(), d.y(), false, reference};
}

/// The deflection the option gives; with `none`, the star model's, shown.
PositionCorrection deflection_row(const SkyCoord<core::GCRF>& sky,
                                  const CorrectionContext& context) {
    StarAnalysisOptions shown = context.options;
    shown.rotation_correction = false;
    if (shown.light_deflection == LightDeflectionModel::none)
        shown.light_deflection = LightDeflectionModel::star;
    auto correction =
        row("light_deflection_" + name_of(shown.light_deflection),
            offset_mas(place_of(sky), corrected(sky, context, shown)),
            "ERFA eraLd, Sun only");
    correction.is_applied =
        context.options.light_deflection != LightDeflectionModel::none;
    return correction;
}

PositionCorrection rotation_row(const SkyCoord<core::GCRF>& sky,
                                const CorrectionContext& context) {
    StarAnalysisOptions without = context.options;
    without.rotation_correction = false;
    StarAnalysisOptions with = context.options;
    with.rotation_correction = true;
    auto correction =
        row("gaia_bright_frame_rotation",
            offset_mas(corrected(sky, context, without),
                       corrected(sky, context, with)),
            "Cantat-Gaudin & Brandt 2021, A&A 649, A124, Table 1");
    correction.is_applied = context.options.rotation_correction;
    return correction;
}

/// The proper motion grows as the star approaches: -mu zeta t^2, with zeta
/// the radial velocity over the distance.
PositionCorrection perspective_row(const CorrectionContext& context) {
    const auto& star = context.star;
    const double years = years_since_gaia_epoch(context.epoch.t);
    const double zeta_per_yr =
        star.details.radial_velocity_km_s.value_or(0.0) *
        star.parallax.to_mas() / (KM_S_PER_AU_YR * MAS_PER_RAD);
    const double scale = -zeta_per_yr * years * years;
    return row("perspective_acceleration",
               {star.pm_ra_cosdec.to_mas_yr() * scale,
                star.pm_dec.to_mas_yr() * scale},
               "radial velocity of Gaia DR3; shown, not applied");
}

}  // namespace

double years_since_gaia_epoch(time::EpochTDB t) {
    return (t.mjd() - GAIA_DR3_EPOCH_MJD) / constants::DAYS_PER_YEAR;
}

SkyPlace place_of(const SkyCoord<core::GCRF>& sky) {
    return {sky.ra().to_deg(), sky.dec().to_deg()};
}

Eigen::Vector2d offset_mas(const SkyPlace& from, const SkyPlace& to) {
    double d_ra_deg = std::remainder(to.ra_deg - from.ra_deg,
                                     constants::FULL_CIRCLE_DEG);
    const double cos_dec = std::cos(from.dec_deg * constants::DEG_TO_RAD);
    return {d_ra_deg * cos_dec * MAS_PER_DEG,
            (to.dec_deg - from.dec_deg) * MAS_PER_DEG};
}

SkyPlace corrected(const SkyCoord<core::GCRF>& sky,
                   const CorrectionContext& context,
                   const StarAnalysisOptions& options) {
    const auto& g = context.geometry;
    const astrometry::occultation::PlaceCorrectionInputs inputs{
        context.star.g_mag, context.epoch.t.mjd(), g.sun_ssb_m - g.earth_ssb_m,
        physics::Distance::from_au(context.epoch.asteroid_distance_au).to_m(),
        options};
    return place_of(astrometry::occultation::corrected_place(sky, inputs));
}

std::vector<PositionCorrection> correction_rows(
    const SkyCoord<core::GCRF>& sky, const CorrectionContext& context) {
    return {deflection_row(sky, context), rotation_row(sky, context),
            perspective_row(context)};
}

}  // namespace astdyn::star::parts
