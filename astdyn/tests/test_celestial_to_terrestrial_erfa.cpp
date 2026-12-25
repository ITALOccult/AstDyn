// Nutation IAU 2006/2000A, CIO locator s and the full GCRS -> ITRS matrix with
// polar motion against ERFA (pyerfa). Reference values: tools/erfa_reference_values.py.
#include <gtest/gtest.h>
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#include "astdyn/coordinates/Nutation.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>

using namespace astdyn;

namespace {
struct ErfaReference {
    double jd_tt, jd_ut1, x_pole_arcsec, y_pole_arcsec;
    double nutation_longitude_rad, nutation_obliquity_rad, cio_locator_rad;
    double gcrs_to_itrs[9];
};

const ErfaReference kErfaReferences[] = {
    {2447892.5,
     2447892.4993,
     0.1,
     0.2,
     5.741112975012542e-05,
     3.1059948968715114e-05,
     2.198656865392858e-08,
     {-0.17809879294402592, 0.9840125917521944, -0.00019805304943313452,
      -0.9840121532390657, -0.178098900646488, -0.0009294440972910927,
      -0.0009498577254379126, 2.9353735791768403e-05, 0.9999995484542278}},
    {2451545.0,
     2451544.9993,
     0.043,
     0.377,
     -6.754425598969513e-05,
     -2.7970831192374137e-05,
     -1.0133965191775001e-08,
     {0.17722093813244424, -0.9841710921266245, -2.2577504378296135e-05,
      0.9841710920633653, 0.1772209374407458, 2.965512376063879e-05,
      -2.5184509047663906e-05, -2.747563599334726e-05, 0.9999999993054149}},
    {2458849.5,
     2458849.4995,
     -0.2,
     0.5,
     -7.996558234083069e-05,
     -8.251412879483326e-06,
     8.021152203861559e-10,
     {-0.16823244225259903, 0.9857472975158891, 0.0003328871390896549,
      -0.9857455059697726, -0.16823277117422136, 0.0018794050758701992,
      0.001908621000374004, -1.1965095457187183e-05, 0.9999981785096977}},
    {2461399.5098,
     2461399.509,
     0.084361,
     0.353692,
     5.053198056459682e-05,
     3.237604110439731e-05,
     -2.5772846744263987e-08,
     {-0.11191576103661044, 0.9937176603499053, 0.00027191966970535006,
      -0.9937141908769348, -0.11191608886985457, 0.0026260049264292488,
      0.0026399396574788036, 2.3680905262442238e-05, 0.9999965150728375}},
    {2465000.25,
     2464999.75,
     0.3,
     -0.1,
     -7.048199402235208e-05,
     -2.9461015493800963e-05,
     5.9209045096753545e-08,
     {-0.6642814300475125, 0.747478731973193, 0.0023931029604770163,
      -0.7474741228546037, -0.6642857391508963, 0.0026253425468120203,
      0.0035520918868509944, -4.481623492244602e-05, 0.99999369029746}},
    {2480000.75,
     2480000.749,
     0.0,
     0.0,
     -7.634737259205773e-05,
     2.1902048885969635e-05,
     3.412540457367664e-09,
     {-0.9165914695374023, 0.3997650478193715, 0.006927085479531992,
      -0.3997539913328155, -0.9166176436432177, 0.002973512306741902,
      0.00753819505905993, -4.3634053822392496e-05, 0.9999715864519956}},
};

constexpr double RAD_TO_MICROARCSEC = 206264806247.09636;
constexpr double EARTH_RADIUS_M = 6378137.0;

double centuries_since_j2000(double jd_tt) { return (jd_tt - 2451545.0) / 36525.0; }

double rotation_angle_between_rad(const Eigen::Matrix3d& a, const Eigen::Matrix3d& b) {
    // acos((trace - 1) / 2) cannot resolve small angles: near 1 its argument
    // moves by one ulp (1.1e-16) per ~1.5e-8 rad, so a two-ulp rounding
    // difference in the trace (FMA under -march=native, for one) reads as
    // ~4000 microarcsec. atan2 of the antisymmetric part over the trace is
    // accurate at every angle.
    const Eigen::Matrix3d m = a * b.transpose();
    const Eigen::Vector3d axis(m(2, 1) - m(1, 2), m(0, 2) - m(2, 0), m(1, 0) - m(0, 1));
    return std::atan2(axis.norm(), m.trace() - 1.0);
}
}  // namespace

TEST(CelestialToTerrestrialErfa, NutationIau2006aMatchesErfa) {
    for (const auto& r : kErfaReferences) {
        const auto nutation = coordinates::nutation_iau2006a(centuries_since_j2000(r.jd_tt));
        EXPECT_LT(std::abs(nutation.longitude_rad - r.nutation_longitude_rad) * RAD_TO_MICROARCSEC, 0.01) << "JD " << r.jd_tt;
        EXPECT_LT(std::abs(nutation.obliquity_rad - r.nutation_obliquity_rad) * RAD_TO_MICROARCSEC, 0.01) << "JD " << r.jd_tt;
    }
}

TEST(CelestialToTerrestrialErfa, CioLocatorMatchesErfa) {
    for (const auto& r : kErfaReferences) {
        astrometry::Angle x, y;
        coordinates::cip_xy(time::EpochTT::from_jd(r.jd_tt), x, y);
        const double s_rad = coordinates::cio_locator_rad(centuries_since_j2000(r.jd_tt), x.to_rad(), y.to_rad());
        // X, Y here come from the bias-precession-nutation matrix, in ERFA from
        // the series eraXy06: they agree to a few microarcsec, s much better.
        EXPECT_LT(std::abs(s_rad - r.cio_locator_rad) * RAD_TO_MICROARCSEC, 0.1) << "JD " << r.jd_tt;
    }
}

TEST(CelestialToTerrestrialErfa, GcrsToItrsWithPolarMotionMatchesErfa) {
    for (const auto& r : kErfaReferences) {
        Eigen::Matrix3d reference;
        for (int i = 0; i < 9; ++i) reference(i / 3, i % 3) = r.gcrs_to_itrs[i];
        const time::PolarMotion pole{r.x_pole_arcsec, r.y_pole_arcsec, true};
        const auto c2t = coordinates::gcrf_to_itrf(time::EpochTT::from_jd(r.jd_tt), time::EpochUT1::from_jd(r.jd_ut1), pole);
        const double angle_rad = rotation_angle_between_rad(c2t.matrix(), reference);
        // 50 microarcsec is 1.5 mm on the Earth's surface.
        EXPECT_LT(angle_rad * RAD_TO_MICROARCSEC, 50.0) << "JD " << r.jd_tt << " (" << angle_rad * EARTH_RADIUS_M * 1000 << " mm)";
    }
}
