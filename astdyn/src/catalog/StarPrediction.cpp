#include "astdyn/catalog/CatalogTypes.hpp"

#include "GaiaDR3CatalogConstants.hpp"

#include <cmath>

namespace astdyn::catalog {

namespace {

namespace k = ::astdyn::constants;

double distance_m(const Parallax& parallax) {
    if (parallax.to_mas() > k::EPSILON)
        return k::PARSEC_TO_M /
               (parallax.to_mas() / gaia_dr3::MAS_PER_ARCSEC);
    return k::PARSEC_TO_M * gaia_dr3::DEFAULT_DISTANCE_PC;
}

/// Unit vectors of increasing RA and Dec at the star.
struct LocalBasis {
    Eigen::Vector3d e_ra;
    Eigen::Vector3d e_dec;
};

LocalBasis local_basis(double ra_rad, double dec_rad) {
    return {Eigen::Vector3d(-std::sin(ra_rad), std::cos(ra_rad), 0.0),
            Eigen::Vector3d(-std::sin(dec_rad) * std::cos(ra_rad),
                            -std::sin(dec_rad) * std::sin(ra_rad),
                            std::cos(dec_rad))};
}

/// Barycentric position [m] at the Gaia epoch plus proper motion drift.
Eigen::Vector3d position_ssb_m(const Star& star, double dt_years) {
    const double dist_m = distance_m(star.parallax);
    const double ra_rad = star.ra.to_rad();
    const double dec_rad = star.dec.to_rad();
    Eigen::Vector3d pos_epoch(dist_m * std::cos(ra_rad) * std::cos(dec_rad),
                              dist_m * std::sin(ra_rad) * std::cos(dec_rad),
                              dist_m * std::sin(dec_rad));
    const LocalBasis basis = local_basis(ra_rad, dec_rad);
    return pos_epoch +
           Eigen::Vector3d(dist_m *
                           (star.pm_ra_cosdec.to_rad_yr() * basis.e_ra +
                            star.pm_dec.to_rad_yr() * basis.e_dec)) *
               dt_years;
}

}  // namespace

SkyCoord<core::GCRF> Star::predict_at(
    time::EpochTDB target_time,
    const std::optional<Eigen::Vector3d>& observer_pos_ssb_m) const {
    const double dt_years =
        (target_time.jd() - k::GAIA_EPOCH_JD) / k::DAYS_PER_YEAR;
    Eigen::Vector3d pos_star_ssb = position_ssb_m(*this, dt_years);
    Eigen::Vector3d rho_vec = observer_pos_ssb_m
                                  ? Eigen::Vector3d(pos_star_ssb -
                                                    *observer_pos_ssb_m)
                                  : pos_star_ssb;
    return SkyCoord<core::GCRF>::from_vector(
        math::Vector3<core::GCRF, Distance>::from_si(rho_vec.x(), rho_vec.y(),
                                                     rho_vec.z()));
}

}  // namespace astdyn::catalog
