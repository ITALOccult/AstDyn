#ifndef ASTDYN_ASTROMETRY_API_HPP
#define ASTDYN_ASTROMETRY_API_HPP

#include <Eigen/Dense>
#include <expected>
#include <memory>
#include <string>

#include "AstrometricTypes.hpp"
#include "astdyn/AstDynEngine.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/time/epoch.hpp"

namespace astdyn {
class AstDynEngine;
namespace ephemeris {
class DE441Provider;
}
}  // namespace astdyn

namespace astdyn::astrometry {

/// Epoch of the orbital elements and epoch of the observation (TDB).
struct ObservationEpochs {
    time::EpochTDB elements;
    time::EpochTDB observation;
};

/// Direction of a star [rad].
struct StarDirectionRad {
    double ra_rad;
    double dec_rad;
};

/** @brief Corrections of a topocentric direction and its uncertainty. */
class TopocentricCorrections {
public:
    using Covariance6 = Eigen::Matrix<double, STATE_SIZE, STATE_SIZE>;

    /// Geocentric position of the observatory [m] in GCRF; zero for the
    /// geocentre ("500"), the barycentre ("@ssb"), no code and unknown
    /// codes.
    static Eigen::Vector3d observatory_offset_gcrf(const std::string& obs_code,
                                                   time::EpochTDB t);

    /**
     * @brief Applica l'aberrazione differenziale (Stellar/Planetary
     * Aberration). Deve essere applicata DOPO la correzione del tempo di luce.
     * Corregge lo spostamento apparente dovuto al moto dell'osservatore durante
     * il tragitto dei fotoni.
     */
    static Eigen::Vector3d aberrazione_differenziale(
        const Eigen::Vector3d& rho_eq,
        const Eigen::Vector3d& earth_velocity_eq);

    /**
     * @brief Compute the 1-sigma cross-track uncertainty in the B-plane.
     *
     * @param covariance_eq 6x6 covariance matrix in Equatorial J2000 (km, km/s)
     * @param rho_eq Vector from observer to body (meters), not used
     * @param velocity_eq Velocity of body (m/s)
     * @param star Star direction
     * @return 1-sigma cross-track uncertainty in km
     */
    static double compute_cross_track_uncertainty(
        const Covariance6& covariance_eq, const Eigen::Vector3d& rho_eq,
        const Eigen::Vector3d& velocity_eq, const StarDirectionRad& star);

    /**
     * @brief Applica la deflessione relativistica (Gravitational Light
     * Deflection). Deve essere applicata su coordinate già corrette per il
     * tempo di luce. Modella la curvatura dello spazio-tempo causata dalla
     * massa del Sole (effetto Schwarzschild).
     */
    static Eigen::Vector3d deflessione_relativistica(
        const Eigen::Vector3d& rho_eq, const Eigen::Vector3d& earth_to_sun_eq);
};

/**
 * @brief Top-level API for computing high-precision astrometric observations.
 */
class AstrometryReducer : public TopocentricCorrections {
public:
    /**
     * @brief Geocentric astrometric RA/Dec with light time and the
     * corrections chosen in a_cfg.
     *
     * @param initial Initial orbital state (Keplerian/Ecliptic).
     * @param epochs Epoch of the elements and of the observation.
     * @param engine_cfg Configuration for the propagator.
     * @param a_cfg Settings for astrometric corrections.
     * @return AstrometricObservation or error.
     */
    static std::expected<AstrometricObservation, AstrometryError>
    compute_observation(
        const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial,
        const ObservationEpochs& epochs, const AstDynConfig& engine_cfg,
        const AstrometricSettings& a_cfg);

    /** @brief Computes an observation starting from truth Cartesian vector
     * (meters, m/s). */
    static std::expected<AstrometricObservation, AstrometryError>
    compute_observation_from_cartesian(
        const physics::CartesianStateTyped<core::GCRF>& initial,
        const ObservationEpochs& epochs, const AstDynConfig& engine_cfg,
        const AstrometricSettings& a_cfg);

    /**
     * @brief Computes a topocentric RA/Dec observation from an observatory
     * code.
     */
    static std::expected<AstrometricObservation, AstrometryError>
    compute_topocentric_observation(
        const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial,
        const ObservationEpochs& epochs, const std::string& obs_code,
        const AstDynConfig& engine_cfg);

private:
    static std::shared_ptr<::astdyn::ephemeris::DE441Provider> sync_ephemeris(
        const std::string& path);

    static Eigen::Vector3d compute_earth_helio(
        std::shared_ptr<::astdyn::ephemeris::DE441Provider> de441,
        const time::EpochTDB& t_obs);

    static AstrometricObservation finalize_observation(
        const Eigen::Vector3d& final_rho_eq);
};

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_API_HPP
