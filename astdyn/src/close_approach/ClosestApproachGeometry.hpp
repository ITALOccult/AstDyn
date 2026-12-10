#pragma once
/// Angular separation between an asteroid and a star, its rate, and the
/// quantities reported at closest approach.

#include <optional>
#include <utility>

namespace astdyn::close_approach::closest {

/// RA and Dec [rad].
struct SkyAngles {
    double ra;
    double dec;
};

/// Asteroid direction [rad] and its rate [rad/day].
struct MovingDirection {
    SkyAngles at;
    SkyAngles rate;
};

/// Separation theta [rad] and d(theta)/dt [rad/day].
///
/// theta = atan2(|p x s|, p . s) with p and s the asteroid and star
/// versors; d(theta)/dt = c dq/dt - q dc/dt with c = p.s, q = |p x s|,
/// dc/dt = p'.s and dq/dt = (p x s).(p' x s) / q (|p| = |s| = 1).
std::pair<double, double> separation_and_rate(const MovingDirection& asteroid,
                                              const SkyAngles& star);

/// Position angle of the star from the asteroid [deg, N = 0, E = 90].
double position_angle_deg(const SkyAngles& asteroid_rad,
                          const SkyAngles& star_rad);

/// Angular rate [arcsec/min] from the RA and Dec rates [deg/day].
double rate_arcsec_min(double vra_degd, double vdec_degd, double dec_deg);

/// Apparent angular diameter [arcsec]; 0 without a diameter.
double apparent_diameter_arcsec(std::optional<double> diameter_km,
                                double dist_au);

}  // namespace astdyn::close_approach::closest
