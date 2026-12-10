#include "ClosestApproachGeometry.hpp"

#include <cmath>

#include "ClosestApproachConstants.hpp"
#include "astdyn/core/Constants.hpp"

namespace astdyn::close_approach::closest {

namespace {

constexpr double RAD_TO_DEG = 1.0 / constants::DEG_TO_RAD;

struct Vec3 {
    double x, y, z;
};

Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x};
}

double dot(const Vec3& a, const Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

Vec3 versor(const SkyAngles& angles) {
    const double cos_d = std::cos(angles.dec);
    return {cos_d * std::cos(angles.ra), cos_d * std::sin(angles.ra),
            std::sin(angles.dec)};
}

/// p' = dp/dt from the RA and Dec rates [rad/day].
Vec3 versor_rate(const MovingDirection& asteroid) {
    const double cos_dec = std::cos(asteroid.at.dec);
    const double sin_dec = std::sin(asteroid.at.dec);
    const double cos_ra = std::cos(asteroid.at.ra);
    const double sin_ra = std::sin(asteroid.at.ra);
    const double vra = asteroid.rate.ra;
    const double vdec = asteroid.rate.dec;
    return {-sin_dec * cos_ra * vdec - cos_dec * sin_ra * vra,
            -sin_dec * sin_ra * vdec + cos_dec * cos_ra * vra, cos_dec * vdec};
}

}  // namespace

// Near zero separation the rate is dominated by p'.s: when dot -> 1,
// atan2 -> 0 and the sign of the derivative flips (L'Hopital limit,
// enough to bracket the minimum).
std::pair<double, double> separation_and_rate(const MovingDirection& asteroid,
                                              const SkyAngles& star) {
    const Vec3 p = versor(asteroid.at);
    const Vec3 s = versor(star);
    const double c = dot(p, s);
    const Vec3 pxs = cross(p, s);
    const double cross_norm =
        std::sqrt(pxs.x * pxs.x + pxs.y * pxs.y + pxs.z * pxs.z);
    const double theta = std::atan2(cross_norm, c);
    const Vec3 dp = versor_rate(asteroid);
    const double dc_dt = dot(dp, s);
    if (!(cross_norm > MIN_CROSS_NORM)) return {theta, -dc_dt};
    const double dcross_dt = dot(pxs, cross(dp, s)) / cross_norm;
    return {theta, c * dcross_dt - cross_norm * dc_dt};
}

double position_angle_deg(const SkyAngles& asteroid_rad,
                          const SkyAngles& star_rad) {
    const double dra = star_rad.ra - asteroid_rad.ra;
    const double cos_ds = std::cos(star_rad.dec);
    const double sin_ds = std::sin(star_rad.dec);
    const double cos_da = std::cos(asteroid_rad.dec);
    const double sin_da = std::sin(asteroid_rad.dec);
    const double pa_rad =
        std::atan2(std::sin(dra) * cos_ds,
                   cos_da * sin_ds - sin_da * cos_ds * std::cos(dra));
    return std::fmod(pa_rad * RAD_TO_DEG + DEGREES_PER_TURN, DEGREES_PER_TURN);
}

double rate_arcsec_min(double vra_degd, double vdec_degd, double dec_deg) {
    const double cos_dec = std::cos(dec_deg * constants::DEG_TO_RAD);
    return std::sqrt(std::pow(vra_degd * cos_dec * ARCSEC_PER_DEG, 2) +
                     std::pow(vdec_degd * ARCSEC_PER_DEG, 2)) /
           MINUTES_PER_DAY;
}

double apparent_diameter_arcsec(std::optional<double> diameter_km,
                                double dist_au) {
    if (!(diameter_km.has_value() && dist_au > 0.0)) return 0.0;
    const double diam_au = diameter_km.value() / AU_TO_KM;
    return (diam_au / dist_au) * RAD_TO_DEG * ARCSEC_PER_DEG;
}

}  // namespace astdyn::close_approach::closest
