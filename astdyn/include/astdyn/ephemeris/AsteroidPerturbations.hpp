/**
 * @file AsteroidPerturbations.hpp
 * @brief Perturbations from massive asteroids
 *
 * Implements gravitational perturbations from the 16 most massive asteroids
 * using simplified orbital elements (AST17 model or similar).
 *
 * Data sources:
 * - AST17: Baer et al. (2011) - 16 asteroids with GM determinations
 * - JPL Small-Body Database: https://ssd.jpl.nasa.gov/sbdb.cgi
 * - Carry (2012): Density measurements
 *
 * Included asteroids (GM > 1 km³/s²):
 * 1 Ceres, 2 Pallas, 4 Vesta, 10 Hygiea, 15 Eunomia, 16 Psyche,
 * 31 Euphrosyne, 52 Europa, 65 Cybele, 87 Sylvia, 88 Thisbe,
 * 511 Davida, 704 Interamnia, 324 Bamberga, 451 Patientia, 107 Camilla
 */

#ifndef ASTDYN_ASTEROID_PERTURBATIONS_HPP
#define ASTDYN_ASTEROID_PERTURBATIONS_HPP

#include <astdyn/coordinates/CartesianState.hpp>
#include <astdyn/core/physics_state.hpp>
#include <astdyn/core/Constants.hpp>
#include <Eigen/Dense>
#include <vector>
#include <string>
#include <memory>

// Forward declaration
namespace astdyn {
namespace io {
class SPKReader;
}
}  // namespace astdyn

#include <astdyn/core/physics_types.hpp>
#include <astdyn/ephemeris/EpochPositions.hpp>
#include <astdyn/astrometry/sky_types.hpp>
#include <astdyn/time/epoch.hpp>
#include "astdyn/core/Switch.hpp"

namespace astdyn {
namespace ephemeris {

/// Name and mass of a perturbing asteroid.
struct AsteroidIdentity {
    int number;                          ///< Asteroid number (displayed/config)
    int naif_id;                         ///< NAIF ID for SPK lookup
    std::string name;                    ///< Name
    physics::GravitationalParameter gm;  ///< Gravitational parameter
};

/// Keplerian elements of a perturbing asteroid.
struct AsteroidOrbitElements {
    physics::Distance a;                 ///< Semi-major axis
    double e;                            ///< Eccentricity
    astrometry::Angle i;                 ///< Inclination
    astrometry::Angle omega;             ///< Argument of perihelion
    astrometry::Angle Omega;             ///< Longitude of ascending node
    astrometry::Angle M0;                ///< Mean anomaly at epoch
};

/**
 * @brief Asteroid data for perturbation calculations
 */
struct AsteroidData : AsteroidIdentity, AsteroidOrbitElements {
    time::EpochTDB epoch;                ///< Epoch
    double mean_motion_deg_day;          ///< Mean motion [deg/day]
    /// False for bodies known only through an SPK (no elements to fall back
    /// on).
    bool has_analytic_elements = true;

    /**
     * @brief Default constructor
     */
    AsteroidData() = default;

    /**
     * @brief Compute mean anomaly at given time
     */
    astrometry::Angle meanAnomalyAt(time::EpochTDB t) const {
        double dt = t.mjd() - epoch.mjd();
        return astrometry::Angle::from_deg(M0.to_deg() +
                                           mean_motion_deg_day * dt)
            .wrap_0_2pi();
    }
};

/** @brief The perturbing asteroids and which of them are enabled. */
class AsteroidSet {
public:
    /**
     * @brief Get list of included asteroids
     */
    const std::vector<AsteroidData>& getAsteroids() const { return asteroids_; }

    /**
     * @brief Enable/disable specific asteroid
     */
    void setAsteroidEnabled(int number, core::Switch state);
    /// As above, from a bool.
    [[deprecated(
        "use setAsteroidEnabled(number, core::Switch); will be "
        "removed by 2027-03-01")]]
    void setAsteroidEnabled(int number, bool enabled);

    /**
     * @brief Check if asteroid is enabled
     */
    bool isAsteroidEnabled(int number) const;

    /**
     * @brief Load the AstDyn default set: Pluto + the 16 most massive asteroids
     * (number = asteroid number, Pluto = 134340).
     */
    void loadAstDynDefaultSet();

    /**
     * @brief Perturbers chosen from the DE441 list (De441Perturbers.hpp).
     *
     * With a non-empty list of asteroid numbers that list is used, otherwise
     * the first most_massive_count bodies of the DE441 list. Pluto is always
     * added. GM from the DE441 list; positions from the SPK, or from the
     * default-set elements for the 17 bodies that have them.
     */
    void loadSelection(int most_massive_count, const std::vector<int>& numbers);

    /**
     * @brief Load the top 30 most massive asteroids
     */
    void loadDefault30Asteroids();

protected:
    std::vector<AsteroidData> asteroids_;
    std::vector<bool> enabled_flags_;
};

/** @brief Positions of the perturbing asteroids, from SPK or elements. */
class AsteroidPositions : public AsteroidSet {
public:
    /**
     * @brief Compute position of asteroid at given time
     * @param asteroid Asteroid data
     * @param t Time
     * @return Heliocentric position in J2000 ecliptic
     */
    math::Vector3<core::ECLIPJ2000, physics::Distance> getPosition(
        const AsteroidData& asteroid, time::EpochTDB t) const;

    /**
     * @brief Drops the bodies with neither an SPK segment nor elements.
     * @return how many were dropped.
     */
    int dropBodiesWithoutPositions();

    /**
     * @brief Load asteroid SPK file for precise positions
     */
    void loadSPK(const std::string& filename);

    /// Closes the SPK file until the next position that needs it.
    void releaseSPKFile();
    /// Opens it again now; throws when it is no longer there.
    void reopenSPKFile();

protected:
    /// Ecliptic positions [AU] at mjd, in the order of getAsteroids().
    EpochPositions::Positions positionsAt(double mjd) const;

    // Optional SPK Reader for precise positions
    std::unique_ptr<io::SPKReader> spk_reader_;
    mutable EpochPositions known_positions_;
};

/// Axes of the position given to AsteroidPerturbations and of its answer.
enum class PerturbationFrame { EQUATORIAL, ECLIPTIC };

/**
 * @brief Provider for massive asteroid perturbations
 *
 * Positions come from an asteroid SPK when one is loaded and covers the
 * body, otherwise from two-body motion on the tabulated elements.
 */
class AsteroidPerturbations : public AsteroidPositions {
public:
    /// Empty set: load one with loadAstDynDefaultSet, loadSelection or
    /// loadDefault30Asteroids.
    AsteroidPerturbations();
    ~AsteroidPerturbations();  // Defined in cpp

    /**
     * @brief Compute perturbation using raw Eigen vectors (AU for pos, MJD for
     * time). Returns acceleration in AU/day^2.
     */
    Eigen::Vector3d computePerturbationRaw(
        const Eigen::Vector3d& pos_au, double mjd,
        const Eigen::Vector3d& sun_pos_bary_au, PerturbationFrame frame) const;
    /// As above; @p in_ecliptic: PerturbationFrame::ECLIPTIC.
    [[deprecated(
        "use the PerturbationFrame overload; will be removed by "
        "2027-03-01")]]
    Eigen::Vector3d computePerturbationRaw(
        const Eigen::Vector3d& pos_au, double mjd,
        const Eigen::Vector3d& sun_pos_bary_au, bool in_ecliptic) const;

    /**
     * @brief dA/dr [1/day^2] of computePerturbationRaw(): the direct pulls
     *        only (the indirect term does not depend on the position), with
     *        the same bodies, frame and minimum distance.
     */
    Eigen::Matrix3d perturbationGradientRaw(const Eigen::Vector3d& pos_au,
                                            double mjd,
                                            PerturbationFrame frame) const;
    /// As above; @p in_ecliptic: PerturbationFrame::ECLIPTIC.
    [[deprecated(
        "use the PerturbationFrame overload; will be removed by "
        "2027-03-01")]]
    Eigen::Matrix3d perturbationGradientRaw(const Eigen::Vector3d& pos_au,
                                            double mjd, bool in_ecliptic) const;
};

/// The built-in perturber sets, as lists of bodies.
namespace perturber_sets {
/// Top 30 massive asteroids at J2000 (BC405-like set).
std::vector<AsteroidData> default_30();
/// Pluto + the 16 most massive asteroids, AstDyS elements at MJD 61200.
std::vector<AsteroidData> astdyn_default_set();
/// See AsteroidPerturbations::loadSelection.
std::vector<AsteroidData> de441_selection(int most_massive_count,
                                          const std::vector<int>& numbers);
}  // namespace perturber_sets

}  // namespace ephemeris
}  // namespace astdyn

#endif  // ASTDYN_ASTEROID_PERTURBATIONS_HPP
