#pragma once
/// Two-body propagation in universal variables, in AU and days.

#include <Eigen/Dense>
#include <optional>

namespace astdyn::orbit_determination::gooding_iod {

/// Stumpff function C(z).
double stumpff_c(double z);

/// Stumpff function S(z).
double stumpff_s(double z);

/// Position [AU] and velocity [AU/day] at the start of a propagation.
struct KeplerStart {
    Eigen::Vector3d position_au;
    Eigen::Vector3d velocity_au_d;
};

/// Position [AU] after dt_days around a centre of parameter mu
/// [AU^3/day^2]; nullopt when the orbit passes through the centre.
std::optional<Eigen::Vector3d> kepler_position(const KeplerStart& start,
                                               double dt_days, double mu);

}  // namespace astdyn::orbit_determination::gooding_iod
