/**
 * @file GaussIOD.hpp
 * @brief Gauss method for Initial Orbit Determination
 * @author ITALOccult AstDyn Team
 * @date 2025-11-25
 *
 * Implements the classical Gauss method for determining a preliminary orbit
 * from three optical observations (RA/Dec).
 *
 * Algorithm:
 * 1. Select three well-separated observations
 * 2. Compute slant ranges using 8th order polynomial (Gauss-Gibbs)
 * 3. Calculate geocentric state vectors
 * 4. Convert to heliocentric and derive orbital elements
 *
 * Reference: Bate, Mueller & White - "Fundamentals of Astrodynamics" (1971)
 */

#ifndef ASTDYN_ORBIT_DETERMINATION_GAUSS_IOD_HPP
#define ASTDYN_ORBIT_DETERMINATION_GAUSS_IOD_HPP

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/orbit_determination/ODDefaults.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/core/physics_types.hpp"
#include "astdyn/math/frame_algebra.hpp"
#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/core/frame_tags.hpp"
#include <vector>
#include <array>
#include <optional>

namespace astdyn::orbit_determination {

/**
 * @brief Settings for Gauss IOD
 */
struct GaussIODSettings {
    int max_iterations = GAUSS_MAX_ITERATIONS;
    physics::Distance tolerance =
        physics::Distance::from_au(GAUSS_TOLERANCE_AU);
    time::TimeDuration min_separation = time::TimeDuration::from_days(1.0);
    time::TimeDuration max_separation =
        time::TimeDuration::from_days(GAUSS_MAX_SEPARATION_DAYS);
    physics::GravitationalParameter mu = physics::GravitationalParameter::sun();
    bool use_light_time = true;
    bool verbose = false;
};

/// State found by the method of Gauss, and its ranges.
struct GaussIODSolution {
    bool success = false;
    std::string error_message;

    // Resulting orbit
    physics::CartesianStateTyped<core::GCRF>
        state;             ///< Heliocentric state at middle obs
    time::EpochTDB epoch;  ///< Epoch of solution

    // Quality indicators
    physics::Distance slant_range_1;  ///< Distance to object at obs 1
    physics::Distance slant_range_2;  ///< Distance to object at obs 2
    physics::Distance slant_range_3;  ///< Distance to object at obs 3
};

/**
 * @brief Result from Gauss IOD
 */
struct GaussIODResult : GaussIODSolution {
    int iterations = 0;               ///< Iterations required

    // Indices of observations used
    int obs_index_1 = NO_OBSERVATION_INDEX;
    int obs_index_2 = NO_OBSERVATION_INDEX;
    int obs_index_3 = NO_OBSERVATION_INDEX;

    /**
     * @brief Print summary
     */
    void print_summary() const;
};

namespace gauss_iod {
struct GaussGeometry;
struct SlantRanges;
}  // namespace gauss_iod

/** @brief Directions, observer positions and settings of the method. */
class GaussIODGeometry {
public:
    /**
     * @brief Constructor
     */
    explicit GaussIODGeometry(
        std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem = nullptr,
        const GaussIODSettings& settings = GaussIODSettings());

    /**
     * @brief Get/set settings
     */
    const GaussIODSettings& settings() const { return settings_; }
    void set_settings(const GaussIODSettings& s) { settings_ = s; }

protected:
    GaussIODSettings settings_;
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris_;

    /**
     * @brief Compute line-of-sight unit vector
     *
     * @param ra Right ascension [rad]
     * @param dec Declination [rad]
     * @return Unit vector in equatorial frame
     */
    Eigen::Vector3d compute_line_of_sight(astrometry::RightAscension ra,
                                          astrometry::Declination dec) const;

    using ObserverPosition = math::Vector3<core::GCRF, physics::Distance>;
    using ObservationTriple =
        std::array<const observations::OpticalObservation*, IOD_OBSERVATIONS>;
    using ObserverTriple = std::array<ObserverPosition, IOD_OBSERVATIONS>;

    /// Observer position; throws without an ephemeris.
    ObserverPosition observer_position(
        const observations::OpticalObservation& obs) const;

    /// Time intervals, lines of sight and observer positions [AU].
    gauss_iod::GaussGeometry geometry_of(const ObservationTriple& obs,
                                         const ObserverTriple& observers) const;
};

/**
 * @brief Gauss method for Initial Orbit Determination
 *
 * Determines a preliminary orbit from three optical observations using
 * the classical Gauss method with 8th order polynomial refinement.
 */
class GaussIOD : public GaussIODGeometry {
public:
    using GaussIODGeometry::GaussIODGeometry;

    /**
     * @brief Determine orbit from observations
     *
     * Automatically selects three well-separated observations and computes
     * a preliminary orbit.
     *
     * @param observations Vector of optical observations (requires ≥3)
     * @return IOD result
     */
    GaussIODResult compute(
        const std::vector<observations::OpticalObservation>& observations);

    /**
     * @brief Determine orbit from three specific observations
     *
     * @param obs1 First observation
     * @param obs2 Second observation (middle, epoch of solution)
     * @param obs3 Third observation
     * @return IOD result
     */
    GaussIODResult compute_from_three(
        const observations::OpticalObservation& obs1,
        const observations::OpticalObservation& obs2,
        const observations::OpticalObservation& obs3);

private:
    /**
     * @brief Select three optimal observations
     *
     * Chooses observations with good time separation and geometry.
     *
     * @param observations All available observations
     * @return Indices of selected observations (or empty if selection fails)
     */
    std::optional<std::array<int, IOD_OBSERVATIONS>> select_observations(
        const std::vector<observations::OpticalObservation>& observations);

    /// Fills ranges, iterations and the middle state of a converged solve.
    void fill_solution(GaussIODResult& result,
                       const gauss_iod::GaussGeometry& geometry,
                       const ObserverTriple& observers,
                       const gauss_iod::SlantRanges& ranges) const;

    /// Middle observation closest to the centre of the arc [i, k].
    std::optional<int> middle_observation(
        const std::vector<observations::OpticalObservation>& observations,
        int i, int k) const;
};

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_ORBIT_DETERMINATION_GAUSS_IOD_HPP
