/**
 * @file GoodingIOD.hpp
 * @brief Gooding's method for Initial Orbit Determination from 3 RA/Dec
 * observations.
 */

#ifndef ASTDYN_ORBIT_DETERMINATION_GOODING_IOD_HPP
#define ASTDYN_ORBIT_DETERMINATION_GOODING_IOD_HPP

#include "astdyn/orbit_determination/ODDefaults.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/core/physics_types.hpp"
#include "astdyn/math/frame_algebra.hpp"
#include "astdyn/core/frame_tags.hpp"
#include <vector>
#include <optional>

namespace astdyn::orbit_determination {

/** @brief Results from Gooding IOD. Gooding can yield multiple candidate
 * orbits. */
struct GoodingIODResult {
    bool success = false;
    std::string error_message;

    struct Solution {
        physics::CartesianStateTyped<core::GCRF>
            state;                           ///< Heliocentric state at t1
        time::EpochTDB epoch;                ///< Epoch t1
        physics::Distance rho1, rho2, rho3;  ///< Slant ranges
        astrometry::Angle rms_error;         ///< Post-fit RMS on obs 2
    };

    std::vector<Solution> solutions;
};

/// Starting slant ranges of the first and last observations.
struct GoodingRangeGuess {
    physics::Distance rho1;
    physics::Distance rho3;
};

/**
 * @brief Gooding's method for Initial Orbit Determination.
 *
 * Iterative method for determining an orbit from 3 RA/Dec observations.
 * Generally more robust than Gauss for long-arc observations.
 *
 * Reference: R.H. Gooding, "A New Procedure for Orbit Determination Based on
 * Three Lines of Sight" (1990)
 */
class GoodingIOD {
public:
    struct Settings {
        int max_iterations;
        double tolerance_rad;  ///< Convergence tolerance for topocentric
                               ///< residuals [rad]
        physics::GravitationalParameter
            mu;  ///< Gravitational parameter of primary body
        bool verbose;

        Settings()
            : max_iterations(GOODING_MAX_ITERATIONS),
              tolerance_rad(GOODING_TOLERANCE_RAD),
              mu(physics::GravitationalParameter::sun()),
              verbose(false) {}
    };

    explicit GoodingIOD(std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem,
                        const Settings& settings = Settings());

    /// Orbit through three observations, starting from the first and
    /// last slant ranges of the guess.
    GoodingIODResult compute(const observations::OpticalObservation& obs1,
                             const observations::OpticalObservation& obs2,
                             const observations::OpticalObservation& obs3,
                             const GoodingRangeGuess& guess);

private:
    Settings settings_;
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem_;
};

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_ORBIT_DETERMINATION_GOODING_IOD_HPP
