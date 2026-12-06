// Catena GCRS->ITRS prima (2000B a 20 termini, s=-XY/2, senza moto polare) e
// dopo (2000A, s06, moto polare IERS) contro ERFA c2i06a / c2t06a.
#include "old_c2t.inc"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#include <cstdio>
using namespace astdyn;
struct Ref { double jd_tt, jd_ut1, xp, yp, c2i[9], c2t[9]; };
static const Ref kRefs[] = {
#include "ref.inc"
};
static Eigen::Matrix3d to_matrix(const double* v) { Eigen::Matrix3d m; for (int i = 0; i < 9; ++i) m(i / 3, i % 3) = v[i]; return m; }
static double angle_mas(const Eigen::Matrix3d& a, const Eigen::Matrix3d& b) {
    const Eigen::Matrix3d m = a * b.transpose();
    // Small rotation: its vector is the antisymmetric part (acos(trace) loses ~4 mas).
    const Eigen::Vector3d v(m(2,1) - m(1,2), m(0,2) - m(2,0), m(1,0) - m(0,1));
    return std::asin(std::min(1.0, 0.5 * v.norm())) * 206264806.247;
}
int main() {
    std::printf("JD_TT        c2i_prima_mas c2i_dopo_mas c2t_prima_mas c2t_prima_m c2t_dopo_mas c2t_dopo_mm\n");
    for (const auto& r : kRefs) {
        const auto tt = time::EpochTT::from_jd(r.jd_tt); const auto ut1 = time::EpochUT1::from_jd(r.jd_ut1);
        const double old_c2i = angle_mas(coordinates_old::cip_rotation(tt).matrix(), to_matrix(r.c2i));
        const double new_c2i = angle_mas(coordinates::cip_rotation(tt).matrix(), to_matrix(r.c2i));
        const double old_c2t = angle_mas(coordinates_old::gcrf_to_itrf(tt, ut1).matrix(), to_matrix(r.c2t));
        const time::PolarMotion pole{r.xp, r.yp, true};
        const double new_c2t = angle_mas(coordinates::gcrf_to_itrf(tt, ut1, pole).matrix(), to_matrix(r.c2t));
        const double mas_to_m = 6378137.0 / 206264806.247;
        std::printf("%.4f %12.3f %12.3e %12.3f %11.3f %12.3e %11.3e\n", r.jd_tt, old_c2i, new_c2i, old_c2t, old_c2t * mas_to_m, new_c2t, new_c2t * mas_to_m * 1000);
    }
}
