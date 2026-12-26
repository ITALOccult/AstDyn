#pragma once
/// Newton iteration of Gooding's method on the first and last slant
/// ranges, matching the direction of the middle observation.

#include <Eigen/Dense>
#include <array>
#include <optional>

#include "IODObserver.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/orbit_determination/GoodingIOD.hpp"

namespace astdyn::orbit_determination::gooding_iod {

/// Epochs, lines of sight and observer positions of the three
/// observations.
struct GoodingGeometry {
    time::EpochTDB t1;
    time::TimeDuration dt13;
    double dt12_days;
    std::array<Eigen::Vector3d, IOD_OBSERVATIONS> los;
    std::array<iod::ObserverPosition, IOD_OBSERVATIONS> observers;
};

/// First and last slant ranges [AU].
struct RangePair {
    double rho1_au;
    double rho3_au;
};

/** @brief Positions of the object along the lines of sight. */
class GoodingRays {
public:
    GoodingRays(const GoodingGeometry& geometry,
                const GoodingIOD::Settings& settings);

    /// Heliocentric state at t1 for converged ranges.
    physics::CartesianStateTyped<core::GCRF> state_at_t1(RangePair rho) const;

    /// Middle slant range implied by a state at t1 and its first range.
    physics::Distance middle_range(
        physics::Distance rho1,
        const physics::CartesianStateTyped<core::GCRF>& state) const;

protected:
    const GoodingGeometry& geometry_;
    const GoodingIOD::Settings& settings_;
    Eigen::Vector3d observer2_au_;
    double ra2_obs_;
    double dec2_obs_;

    iod::ObserverPosition object_position(int index, double rho_au) const;
};

/// Solves for the ranges whose Lambert arc passes through the middle
/// line of sight.
class GoodingSolver : public GoodingRays {
public:
    using GoodingRays::GoodingRays;

    /// Converged ranges from a starting pair; nullopt on failure.
    std::optional<RangePair> converged(RangePair start) const;

private:
    std::optional<Eigen::Vector3d> predicted_middle_au(RangePair rho) const;
    std::optional<Eigen::Vector2d> residual(RangePair rho) const;
    std::optional<Eigen::Matrix2d> jacobian_at(
        RangePair rho, const Eigen::Vector2d& residuals) const;
    std::optional<RangePair> newton_step(
        RangePair rho, const Eigen::Vector2d& residuals) const;
};

}  // namespace astdyn::orbit_determination::gooding_iod
