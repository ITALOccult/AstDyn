#include "OccultationGeometry.hpp"

#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/core/Constants.hpp"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace astdyn::astrometry::occultation {

namespace {

using CubicCoefficients = std::array<double, CUBIC_COEFFICIENTS>;

double arcsec_per_hour(double deg_per_day) {
    return (deg_per_day / HOURS_PER_DAY) * ARCSEC_PER_DEGREE;
}

/// Shadow-axis samples, seconds from the closest approach.
struct AxisSamples {
    std::vector<double> t_s;
    std::vector<double> xi_m;
    std::vector<double> eta_m;
};

/// Half width of the sampling window. Near a segment edge the window
/// shrinks: a fit over a shorter interval beats an extrapolation.
double half_window_h(const catalog::ChebyshevSegment& segment, double jd_ca) {
    const double margin_h =
        std::min(jd_ca - segment.t_start, segment.t_end - jd_ca) *
        HOURS_PER_DAY;
    if (margin_h < MOTION_HALF_WINDOW_H)
        return std::max(MIN_MOTION_HALF_WINDOW_H,
                        margin_h * MOTION_EDGE_FRACTION);
    return MOTION_HALF_WINDOW_H;
}

/// Shadow axis at @p jd_tdb of the body of @p segment.
OccultationParameters axis_at(const catalog::ChebyshevSegment& segment,
                              const SkyDirection& star, double jd_tdb) {
    const auto body =
        sighting_at(segment, time::EpochTDB::from_jd(jd_tdb).jd());
    return fundamental_plane_geometry(star, body.place, body.distance);
}

/// Stores the axis of @p at, @p hours from the approach, as sample @p i.
void store_sample(AxisSamples& samples, int i, double hours,
                  const OccultationParameters& at) {
    samples.t_s[i] = hours * constants::SECONDS_PER_HOUR;
    samples.xi_m[i] = at.xi_ca.to_m();
    samples.eta_m[i] = at.eta_ca.to_m();
}

AxisSamples sample_axis(const OccultationParameters& params,
                        const catalog::ChebyshevSegment& segment,
                        const SkyDirection& star) {
    const double half_h = half_window_h(segment, params.t_ca.jd());
    AxisSamples samples{std::vector<double>(MOTION_SAMPLES),
                        std::vector<double>(MOTION_SAMPLES),
                        std::vector<double>(MOTION_SAMPLES)};
    for (int i = 0; i < MOTION_SAMPLES; ++i) {
        const double hours = -half_h + 2.0 * half_h * i / (MOTION_SAMPLES - 1);
        store_sample(
            samples, i, hours,
            axis_at(segment, star, params.t_ca.jd() + hours / HOURS_PER_DAY));
    }
    return samples;
}

/// Powers 0 to 3 of the times @p t, one row for each.
Eigen::MatrixXd cubic_design(const std::vector<double>& t) {
    Eigen::MatrixXd design(MOTION_SAMPLES, CUBIC_COEFFICIENTS);
    for (int i = 0; i < MOTION_SAMPLES; ++i) {
        double power = 1.0;
        for (int j = 0; j < CUBIC_COEFFICIENTS; ++j) {
            design(i, j) = power;
            power *= t[i];
        }
    }
    return design;
}

/// Least squares fit of f(t) = c0 + c1 t + c2 t^2 + c3 t^3.
CubicCoefficients fit_cubic(const std::vector<double>& t,
                            const std::vector<double>& y) {
    Eigen::VectorXd values(MOTION_SAMPLES);
    for (int i = 0; i < MOTION_SAMPLES; ++i) values(i) = y[i];
    const Eigen::VectorXd c =
        cubic_design(t).colPivHouseholderQr().solve(values);
    CubicCoefficients out{};
    for (int j = 0; j < CUBIC_COEFFICIENTS; ++j) out[j] = c(j);
    return out;
}

}  // namespace

Eigen::Vector3d unit_vector(double ra_rad, double dec_rad) {
    return Eigen::Vector3d(std::cos(dec_rad) * std::cos(ra_rad),
                           std::cos(dec_rad) * std::sin(ra_rad),
                           std::sin(dec_rad));
}

AsteroidSighting sighting_at(const catalog::ChebyshevSegment& segment,
                             double jd) {
    const auto [pos, vel] = segment.evaluate_full(jd);
    return {{RightAscension::from_deg(std::get<0>(pos)),
             Declination::from_deg(std::get<1>(pos))},
            physics::Distance::from_au(std::get<2>(pos)),
            Angle::from_arcsec(arcsec_per_hour(std::get<0>(vel))),
            Angle::from_arcsec(arcsec_per_hour(std::get<1>(vel)))};
}

namespace {

/// Axes of the fundamental plane: k towards the star, east and north in it.
struct FundamentalPlane {
    Eigen::Vector3d k;
    Eigen::Vector3d east;
    Eigen::Vector3d north;
};

FundamentalPlane fundamental_plane_of(const SkyDirection& star) {
    const double as = star.ra.to_rad();
    const Eigen::Vector3d k = unit_vector(as, star.dec.to_rad());
    const Eigen::Vector3d east(-std::sin(as), std::cos(as), 0.0);
    return {k, east, k.cross(east)};
}

}  // namespace

OccultationParameters fundamental_plane_geometry(
    const SkyDirection& star, const SkyDirection& asteroid,
    const physics::Distance& distance) {
    const FundamentalPlane plane = fundamental_plane_of(star);
    const Eigen::Vector3d r_ast =
        distance.to_m() *
        unit_vector(asteroid.ra.to_rad(), asteroid.dec.to_rad());
    const Eigen::Vector3d r_sub_gcrf = r_ast - (r_ast.dot(plane.k)) * plane.k;

    OccultationParameters params;
    params.xi_ca = physics::Distance::from_m(r_sub_gcrf.dot(plane.east));
    params.eta_ca = physics::Distance::from_m(r_sub_gcrf.dot(plane.north));
    params.impact_parameter = physics::Distance::from_m(r_sub_gcrf.norm());
    return params;
}

void set_shadow_velocity(OccultationParameters& params,
                         const Declination& star_dec,
                         const AsteroidSighting& asteroid) {
    const double r_m = asteroid.distance.to_m();
    params.dxi_dt = physics::Velocity::from_ms(
        r_m * (asteroid.dra_dt.to_rad() / constants::SECONDS_PER_HOUR) *
        std::cos(star_dec.to_rad()));
    params.deta_dt = physics::Velocity::from_ms(
        r_m * (asteroid.ddec_dt.to_rad() / constants::SECONDS_PER_HOUR));

    const double vx = params.dxi_dt.to_ms();
    const double vy = params.deta_dt.to_ms();
    params.shadow_velocity =
        physics::Velocity::from_ms(std::sqrt(vx * vx + vy * vy));
    params.position_angle = Angle::from_rad(std::atan2(vx, vy)).wrap_0_2pi();
    params.relative_velocity_mag = params.shadow_velocity;
}

void set_higher_order_motion(OccultationParameters& params,
                             const catalog::ChebyshevSegment& segment,
                             const SkyDirection& star) {
    const auto samples = sample_axis(params, segment, star);
    const auto cx = fit_cubic(samples.t_s, samples.xi_m);
    const auto cy = fit_cubic(samples.t_s, samples.eta_m);
    // The polynomial coefficients are the derivatives over the factorial:
    // c2 = f''/2, c3 = f'''/6. The derivatives are what is kept.
    params.d2xi_dt2 = 2.0 * cx[QUADRATIC_TERM];
    params.d3xi_dt3 = CUBIC_TERM_FACTORIAL * cx[CUBIC_TERM];
    params.d2eta_dt2 = 2.0 * cy[QUADRATIC_TERM];
    params.d3eta_dt3 = CUBIC_TERM_FACTORIAL * cy[CUBIC_TERM];
}

}  // namespace astdyn::astrometry::occultation
