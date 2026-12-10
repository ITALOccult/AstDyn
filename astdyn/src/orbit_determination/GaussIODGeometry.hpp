#pragma once
/// Classical Gauss method in AU and days: slant ranges and middle state.

#include <Eigen/Dense>
#include <array>
#include <optional>
#include <utility>

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/orbit_determination/GaussIOD.hpp"

namespace astdyn::orbit_determination::gauss_iod {

using ObserverPosition = math::Vector3<core::GCRF, physics::Distance>;

/// Times from the middle observation [days], lines of sight and observer
/// positions [AU] of the three observations.
struct GaussGeometry {
    double tau1_days;
    double tau3_days;
    std::array<Eigen::Vector3d, IOD_OBSERVATIONS> los;
    std::array<Eigen::Vector3d, IOD_OBSERVATIONS> observer_au;
};

/// Converged slant ranges and the iterations they took.
struct SlantRanges {
    std::array<physics::Distance, IOD_OBSERVATIONS> rho;
    int iterations;
};

/// Lagrange f and g series to third order in tau [days].
std::pair<double, double> fg_series(double u, double tau_days);

/// Slant ranges by fixed-point iteration on the middle one; nullopt when
/// the geometry is degenerate or the iteration does not converge.
std::optional<SlantRanges> solve_slant_ranges(const GaussGeometry& geometry,
                                              const GaussIODSettings& settings);

/// Heliocentric state at the middle observation from the three positions.
physics::CartesianStateTyped<core::GCRF> middle_state(
    const std::array<ObserverPosition, IOD_OBSERVATIONS>& radius,
    const GaussGeometry& geometry, const GaussIODSettings& settings,
    time::EpochTDB t2_tdb);

}  // namespace astdyn::orbit_determination::gauss_iod
