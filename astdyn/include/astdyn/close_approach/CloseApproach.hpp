/**
 * @file CloseApproach.hpp
 * @brief Close approach detection and analysis
 * @author ITALOccult AstDyn Team
 * @date 2025-11-24
 *
 * Detects and characterizes close approaches between small bodies and planets.
 * Implements b-plane analysis for impact probability assessment.
 *
 * Key concepts:
 * - Close approach: When an object passes within a specified distance of a
 * planet
 * - b-plane: Target plane perpendicular to approach velocity at planetary
 * distance
 * - MOID: Minimum Orbit Intersection Distance between two orbits
 *
 * Mathematical foundation:
 * - b-plane coordinates (ξ, ζ) characterize approach geometry
 * - Miss distance: b = √(ξ² + ζ²)
 * - Impact parameter mapping for uncertainty propagation
 */

#ifndef ASTDYN_CLOSE_APPROACH_HPP
#define ASTDYN_CLOSE_APPROACH_HPP

#include "astdyn/core/physics_state.hpp"
#include "astdyn/propagation/Propagator.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/math/frame_algebra.hpp"
#include "astdyn/core/physics_types.hpp"
#include "astdyn/core/frame_tags.hpp"
#include <vector>
#include <memory>
#include <map>
#include <optional>
#include "astdyn/close_approach/CloseApproachConstants.hpp"

namespace astdyn::close_approach {

/**
 * @brief B-plane coordinates
 *
 * The b-plane is perpendicular to the incoming asymptote at the
 * target body's distance. Coordinates (ξ, ζ) define the miss distance.
 */
struct BPlaneCoordinates {
    double xi;           ///< ξ coordinate [m]
    double zeta;         ///< ζ coordinate [m]
    double b_magnitude;  ///< Miss distance |b| = √(ξ²+ζ²) [m]
    double theta;        ///< Angle arctan2(ζ,ξ) [rad]

    /**
     * @brief Compute miss distance
     */
    double miss_distance() const { return std::sqrt(xi * xi + zeta * zeta); }
};

/// Time, distance and heliocentric states of an approach.
struct CloseApproachStates {
    time::EpochTDB time;  ///< Time of closest approach
    BodyType body;        ///< Target body

    // Geometric quantities at closest approach
    double distance;               ///< Distance from body center [m]
    double relative_velocity_mag;  ///< |v_rel| [m/s]
    math::Vector3<core::GCRF, physics::Distance>
        position_object;  ///< Object heliocentric position [m]
    math::Vector3<core::GCRF, physics::Velocity>
        velocity_object;  ///< Object heliocentric velocity [m/s]
};

/**
 * @brief Single close approach event
 */
struct CloseApproach : CloseApproachStates {
    math::Vector3<core::GCRF, physics::Distance>
        position_body;  ///< Body heliocentric position [m]
    math::Vector3<core::GCRF, physics::Velocity>
        velocity_body;  ///< Body heliocentric velocity [m/s]

    // Relative coordinates
    math::Vector3<core::GCRF, physics::Distance>
        rel_position;  ///< Object position relative to body [m]
    math::Vector3<core::GCRF, physics::Velocity>
        rel_velocity;  ///< Object velocity relative to body [m/s]

    // B-plane analysis
    std::optional<BPlaneCoordinates> b_plane;  ///< Target plane coordinates

    /**
     * @brief Check if approach is within specified threshold
     */
    bool is_close(double threshold_meters) const {
        return distance < threshold_meters;
    }

    /**
     * @brief Get distance in planetary radii
     */
    double distance_in_radii(double planet_radius_meters) const {
        return distance / planet_radius_meters;
    }
};

/**
 * @brief Settings for close approach detection
 */
struct CloseApproachSettings {
    double detection_distance =
        DEFAULT_DETECTION_DISTANCE_AU *
        METERS_PER_AU;  ///< Detection threshold [m] (default 0.05 AU)
    double min_distance =
        DEFAULT_MIN_DISTANCE_AU *
        METERS_PER_AU;  ///< Minimum distance for numerical stability [m]
    bool compute_b_plane = true;  ///< Compute b-plane coordinates
    bool refine_time = true;      ///< Refine time of closest approach
    double time_tolerance =
        DEFAULT_TIME_TOLERANCE_DAYS;  ///< Time refinement tolerance [days]
    int max_refinement_iter =
        DEFAULT_MAX_REFINEMENT_ITERATIONS;  ///< Maximum iterations for time
                                            ///< refinement

    // Bodies to check (empty = check all)
    std::vector<BodyType> bodies_to_check;

    /**
     * @brief Check if should monitor body
     */
    bool should_check_body(BodyType body) const {
        if (bodies_to_check.empty()) return true;
        return std::find(bodies_to_check.begin(), bodies_to_check.end(),
                         body) != bodies_to_check.end();
    }
};

/// Ephemeris body of a close-approach body. BodyType::MOON (10) is not
/// CelestialBody 10, which is the Sun.
ephemeris::CelestialBody celestial_body_of(BodyType body);

/// Close-approach body of an ephemeris body; nullopt for the Sun, which
/// has none.
std::optional<BodyType> body_type_of(ephemeris::CelestialBody body);

/** @brief Distances to the bodies and geometry of an approach. */
class CloseApproachGeometry {
public:
    /**
     * @brief Construct detector
     *
     * @param propagator Orbital propagator
     * @param settings Detection settings
     */
    CloseApproachGeometry(
        std::shared_ptr<propagation::Propagator> propagator,
        std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris,
        const CloseApproachSettings& settings = CloseApproachSettings());

    /**
     * @brief Compute b-plane coordinates for a close approach
     *
     * @param ca Close approach (must have position/velocity filled)
     * @return B-plane coordinates
     */
    BPlaneCoordinates compute_b_plane(const CloseApproach& ca) const;

    /**
     * @brief Get current settings
     */
    const CloseApproachSettings& settings() const { return settings_; }

    /**
     * @brief Update settings
     */
    void set_settings(const CloseApproachSettings& settings) {
        settings_ = settings;
    }

protected:
    std::shared_ptr<propagation::Propagator> propagator_;
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris_;
    CloseApproachSettings settings_;

    using GcrfState = physics::CartesianStateTyped<core::GCRF>;

    /// Distance from a body at the previous step [m] and whether it was
    /// decreasing there: a minimum is the turn from decreasing to growing.
    struct BodyTrend {
        double distance_m;
        bool is_approaching;
    };

    using BodyDistances = std::map<BodyType, BodyTrend>;

    /// Distance from each body [m] at time t.
    BodyDistances distances_at(time::EpochTDB t, const GcrfState& state,
                               const std::vector<BodyType>& bodies) const;

    double compute_distance(time::EpochTDB t, const GcrfState& state,
                            BodyType body) const;

    CloseApproach build_approach(time::EpochTDB t, const GcrfState& state,
                                 BodyType body) const;
};

/**
 * @brief Close approach detector
 *
 * Monitors propagation to detect close approaches to specified bodies.
 * Uses distance monitoring and root finding for accurate timing.
 */
class CloseApproachDetector : public CloseApproachGeometry {
public:
    using CloseApproachGeometry::CloseApproachGeometry;

    /**
     * @brief Find close approaches in time interval
     *
     * Propagates orbit and detects all close approaches to monitored bodies.
     *
     * @param initial_state Initial orbital state
     * @param t_start Start time [MJD TDB]
     * @param t_end End time [MJD TDB]
     * @return Vector of detected close approaches (sorted by time)
     */
    std::vector<CloseApproach> detect(
        const physics::CartesianStateTyped<core::GCRF>& initial_state,
        time::EpochTDB t_start, time::EpochTDB t_end);

    /**
     * @brief Find close approaches (Keplerian initial state)
     */
    std::vector<CloseApproach> detect(
        const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial_orbit,
        time::EpochTDB t_start, time::EpochTDB t_end);

private:
    /// One search step: from t_prev_mjd (prev_state) to t_next. A minimum
    /// found at the end of the step can lie in the step before it, so the
    /// refinement searches from t_bracket_mjd (one step back, not before the
    /// start of the search).
    struct ScanStep {
        double t_bracket_mjd;
        double t_prev_mjd;
        time::EpochTDB t_next;
        const GcrfState& prev_state;
        const GcrfState& current_state;
    };

    /// Where the search has come: epoch, state and distances there.
    struct ScanState {
        time::EpochTDB t_start;
        time::EpochTDB t;
        GcrfState state;
        BodyDistances distances;
    };

    /// Moves the search on to @p t_next, recording the approaches met.
    void advance_scan(ScanState& scan, time::EpochTDB t_next,
                      std::vector<CloseApproach>& approaches);

    /// Records the approach to body when the distance passed a minimum
    /// inside the detection distance during the step.
    void check_body_approaches(BodyType body, const ScanStep& step,
                               BodyDistances& prev_distances,
                               std::vector<CloseApproach>& approaches);

    /// Approach at the refined time of the step, if close enough.
    std::optional<CloseApproach> approach_in(const ScanStep& step,
                                             BodyType body) const;

    /// Golden-section search of the minimum distance inside the bracket of
    /// the step.
    time::EpochTDB detect_approach_time(const ScanStep& step,
                                        BodyType body) const;
};

/**
 * @brief Minimum Orbit Intersection Distance (MOID) calculator
 *
 * Computes the minimum possible distance between two orbits.
 * Useful for preliminary impact risk assessment.
 */
class MOIDCalculator {
public:
    /**
     * @brief Compute MOID between object and planet orbits
     *
     * Uses optimization to find the minimum distance between
     * the two orbital paths (not time-dependent).
     *
     * @param object_orbit Small body orbit
     * @param planet Planet identifier
     * @return MOID [m]
     */
    static double compute_moid(
        const propagation::KeplerianElements& object_orbit, BodyType planet);

    /**
     * @brief Compute MOID between two arbitrary orbits
     *
     * @param orbit1 First orbit
     * @param orbit2 Second orbit
     * @return MOID [m]
     */
    static double compute_moid(const propagation::KeplerianElements& orbit1,
                               const propagation::KeplerianElements& orbit2);

private:
    /**
     * @brief Get mean orbital elements for a planet
     * These elements are J2000 approximations useful for MOID estimation.
     */
    static propagation::KeplerianElements get_planet_mean_elements(
        BodyType planet);

    /**
     * @brief Objective function for MOID optimization
     *
     * Computes distance² between two points on orbits given
     * their true anomalies.
     *
     * @param f1 True anomaly on orbit 1 [rad]
     * @param f2 True anomaly on orbit 2 [rad]
     * @param orbit1 First orbit
     * @param orbit2 Second orbit
     * @return Distance² [m²]
     */
    static double distance_squared(
        double f1, double f2, const propagation::KeplerianElements& orbit1,
        const propagation::KeplerianElements& orbit2);
};

}  // namespace astdyn::close_approach

#endif  // ASTDYN_CLOSE_APPROACH_HPP
