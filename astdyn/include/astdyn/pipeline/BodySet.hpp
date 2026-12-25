#pragma once
/**
 * @file BodySet.hpp
 * @brief Phase 5 of the occultation pipeline: the bodies and their ephemerides.
 *
 * A BodySet holds, for one time window, every body that can occult a star:
 * asteroids with an orbit (numerically integrated, then fitted with Chebyshev
 * polynomials), bodies read from an SPK kernel, and satellites given by their
 * mutual orbit around a primary already in the set. It also keeps the orbit,
 * covariance and physical data that the later phases need.
 *
 * @code
 * using namespace astdyn::pipeline;
 * BodySet bodies(session.config(), window);
 * bodies.add_asteroid("9091", orbit, physics);
 * @endcode
 */

#include "astdyn/astrometry/ChebyshevEphemerisManager.hpp"
#include "astdyn/io/SPKReader.hpp"
#include "astdyn/pipeline/AsteroidPhysics.hpp"
#include "astdyn/pipeline/Inputs.hpp"
#include "astdyn/pipeline/Orbit.hpp"

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace astdyn::pipeline {

/// Heliocentric ecliptic J2000 Cartesian state.
using CartesianState = physics::CartesianStateTyped<core::ECLIPJ2000>;
/// Orbit of a satellite around its primary (km, degrees, days).
using MutualOrbit = astrometry::OrbitingChebyshevEphemeris::OrbitaMutua;

/// Name, size and orbit of a body.
struct BodyOrbit {
    std::string id;
    AsteroidPhysics physics;
    std::optional<KeplerianElements>
        elements;  ///< absent for SPK bodies and satellites
    std::optional<CartesianState>
        initial_state;  ///< state at the elements' epoch
    std::optional<astdyn::Matrix6d>
        covariance_au_day;  ///< at initial_state's epoch
};

/// What the later phases know about one body of the set.
struct PreparedBody : BodyOrbit {
    std::string orbit_source = DEFAULT_ORBIT_SOURCE;  ///< named in the outputs
    bool is_gaia_fpr_missing = false;  ///< see LoadedOrbit
    astrometry::OrbitUsed fit;         ///< see LoadedOrbit
};

/** @brief The bodies prepared for the search and their ephemerides. */
class BodyRegistry {
public:
    BodyRegistry(const AstDynConfig& engine_config, const TimeWindow& window);

    /// Identifiers in the order the bodies were added.
    [[nodiscard]] const std::vector<std::string>& ids() const { return ids_; }
    /// The body @p id, or nullptr.
    [[nodiscard]] const PreparedBody* find(const std::string& id) const;
    [[nodiscard]] bool has_any_covariance() const;
    [[nodiscard]] const TimeWindow& window() const { return window_; }
    /// The Chebyshev ephemerides, as OccultationLogic wants them.
    [[nodiscard]] astrometry::ChebyshevEphemerisManager& ephemerides() {
        return ephemerides_;
    }

protected:
    void remember(PreparedBody body);

    TimeWindow window_;
    astrometry::ChebyshevEphemerisManager ephemerides_;
    std::vector<std::string> ids_;
    std::map<std::string, PreparedBody> bodies_;
};

/**
 * @brief Bodies searched for occultations over one time window.
 *
 * Adding a body computes its Chebyshev ephemeris over the window, which is
 * the expensive step (a numerical integration per asteroid).
 */
class BodySet : public BodyRegistry {
public:
    using BodyRegistry::BodyRegistry;

    /// Integrates @p orbit over the window. @throws std::exception if the
    /// propagation fails.
    void add_asteroid(const std::string& id, const LoadedOrbit& orbit,
                      const AsteroidPhysics& physics);

    /// Reads the body with NAIF code @p naif_id from @p kernel.
    void add_spk_body(const std::string& id, int naif_id,
                      std::shared_ptr<io::SPKReader> kernel,
                      const AsteroidPhysics& physics);

    /**
     * @brief Adds a satellite on @p orbit around @p primary_id.
     * @throws std::runtime_error when the primary is not an asteroid of the set
     *         or the mutual orbit has no period.
     */
    void add_satellite(const std::string& id, const std::string& primary_id,
                       const MutualOrbit& orbit,
                       const AsteroidPhysics& physics);

private:
    std::vector<std::shared_ptr<io::SPKReader>> kernels_;
};

}  // namespace astdyn::pipeline
