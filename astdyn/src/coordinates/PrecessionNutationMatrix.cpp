/**
 * @file PrecessionNutationMatrix.cpp
 * @brief Bias-precession-nutation (IAU 2006/2000A): apparent place and CIP.
 */
#include "CelestialToTerrestrialConstants.hpp"
#include "ElementaryRotations.hpp"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#include "astdyn/coordinates/Nutation.hpp"
#include "astdyn/core/Constants.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::coordinates {
namespace {

using namespace c2t;
using namespace rotations;

double quintic_rad(double t, const QuinticArcsec& p) {
    return (p.c0 +
            (p.c1 + (p.c2 + (p.c3 + (p.c4 + p.c5 * t) * t) * t) * t) * t) *
           ARCSEC_TO_RAD;
}

/// Bias-precession-nutation matrix (IAU 2006/2000A): GCRS -> true of date.
Eigen::Matrix3d bpn_matrix(double jd_tt) {
    const double t = (jd_tt - constants::JD2000) / constants::DAYS_PER_CENTURY;
    const double gamb = quintic_rad(t, FW_GAMMA_BAR);
    const double phib = quintic_rad(t, FW_PHI_BAR);
    const double psib = quintic_rad(t, FW_PSI_BAR);
    const double epsa = quintic_rad(t, FW_EPSILON_A);
    const NutationAngles nutation = nutation_iau2006a(t);
    return Rx(-(epsa + nutation.obliquity_rad)) *
           Rz(-(psib + nutation.longitude_rad)) * Rx(phib) * Rz(gamb);
}

}  // namespace

EquatorOfDatePlace apparent_place(time::EpochTT tt, astrometry::Angle ra_icrs,
                                  astrometry::Angle dec_icrs) {
    const double a = ra_icrs.to_rad(), d = dec_icrs.to_rad();
    const Eigen::Vector3d w =
        bpn_matrix(tt.jd()) * Eigen::Vector3d(std::cos(d) * std::cos(a),
                                              std::cos(d) * std::sin(a),
                                              std::sin(d));
    double ra = std::atan2(w.y(), w.x());
    if (ra < 0.0) ra += TWO_PI;
    return {
        astrometry::Angle::from_rad(ra),
        astrometry::Angle::from_rad(std::asin(std::clamp(w.z(), -1.0, 1.0)))};
}

void cip_xy(time::EpochTT tt, astrometry::Angle& X, astrometry::Angle& Y) {
    const Eigen::Matrix3d rnpb = bpn_matrix(tt.jd());
    X = astrometry::Angle::from_rad(rnpb(2, 0));
    Y = astrometry::Angle::from_rad(rnpb(2, 1));
}

}  // namespace astdyn::coordinates
