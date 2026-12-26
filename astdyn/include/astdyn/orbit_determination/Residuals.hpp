/**
 * @file Residuals.hpp
 * @brief Observation residual calculations (O-C)
 * @author ITALOccult AstDyn Team
 * @date 2025-11-24
 *
 * Computes residuals (Observed minus Computed) for various observation types.
 * This is the foundation for orbit determination via differential corrections.
 */

#ifndef ASTDYN_ORBIT_DETERMINATION_RESIDUALS_HPP
#define ASTDYN_ORBIT_DETERMINATION_RESIDUALS_HPP

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/orbit_determination/ODDefaults.hpp"
#include <Eigen/Cholesky>
#include "astdyn/core/Types.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/core/physics_types.hpp"
#include "astdyn/math/frame_algebra.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/core/frame_tags.hpp"
#include "astdyn/core/Switch.hpp"
#include <vector>
#include <optional>
#include <memory>

namespace astdyn {
namespace propagation {
class Propagator;
}
}  // namespace astdyn

namespace astdyn::orbit_determination {

/// O - C of an observation and its weights.
struct WeightedResidual {
    time::EpochUTC time;           ///< Observation epoch
    std::string observatory_code;  ///< Observatory

    // Angular residuals
    astrometry::Angle residual_ra;   ///< O-C in right ascension (σ_α*cos(δ))
    astrometry::Angle residual_dec;  ///< O-C in declination

    // Weights (1/sigma^2)
    double weight_ra;   ///< Weight for RA equation
    double weight_dec;  ///< Weight for Dec equation

    // Normalized residuals (dimensionless)
    double normalized_ra;   ///< (O-C) / sigma_ra
};

/**
 * @brief Single observation residual
 */
struct ObservationResidual : WeightedResidual {
    double normalized_dec;  ///< (O-C) / sigma_dec

    // Computed values
    astrometry::RightAscension computed_ra;  ///< Computed RA
    astrometry::Declination computed_dec;    ///< Computed Dec

    // Geometry
    physics::Distance range;       ///< Topocentric distance
    physics::Velocity range_rate;  ///< Topocentric range rate

    // Quality flags
    bool outlier;        ///< Marked as outlier?
    double chi_squared;  ///< χ² = (normalized_ra)² + (normalized_dec)²

    /**
     * @brief Check if residual is within tolerance
     */
    bool is_outlier(double sigma_threshold = RESIDUAL_OUTLIER_SIGMA) const {
        return (std::abs(normalized_ra) > sigma_threshold ||
                std::abs(normalized_dec) > sigma_threshold);
    }
};

/**
 * @brief Whitening of a correlated (alpha*, delta) pair: L^-1, with C = L L^T
 * [rad].
 *
 * Applied to the residual pair and to the two rows of the design matrix, it
 * turns r^T C^-1 r into a plain sum of squares, so a correlated observation
 * enters the least squares exactly and the rest of the solver is unchanged.
 */
inline std::optional<Eigen::Matrix2d> whitening_matrix(
    const observations::OpticalObservation& obs) {
    if (!obs.radec_covariance_arcsec2) return std::nullopt;
    const double arcsec_rad = constants::ARCSEC_TO_RAD;
    const Eigen::Matrix2d cov_rad2 =
        *obs.radec_covariance_arcsec2 * (arcsec_rad * arcsec_rad);
    Eigen::LLT<Eigen::Matrix2d> llt(cov_rad2);
    if (llt.info() != Eigen::Success) return std::nullopt;
    return Eigen::Matrix2d(llt.matrixL().solve(Eigen::Matrix2d::Identity()));
}

/// Counts and RMS of the residuals.
struct ResidualRms {
    // Inizializzati: quando il ciclo di correzione esce prima di calcolare le
    // statistiche, questi campi venivano letti comunque e portavano valori
    // indeterminati fino all'export (num_observations = -156740344 su Askania).
    int num_observations = 0;
    int num_outliers = 0;
    int degrees_of_freedom = 0;  ///< N_obs - N_params

    // RMS residuals
    astrometry::Angle rms_ra;
    astrometry::Angle rms_dec;
    astrometry::Angle rms_total;

    // Weighted RMS (normalized)
    double weighted_rms = 0.0;
};

/**
 * @brief Statistics for residual set
 */
struct ResidualStatistics : ResidualRms {
    // Chi-squared test
    double chi_squared = 0.0;
    double reduced_chi_squared = 0.0;  ///< χ²/dof

    // Max residuals
    astrometry::Angle max_abs_ra;
    astrometry::Angle max_abs_dec;
};

/**
 * @brief Heliocentric position [m] and velocity [m/s] in GCRF.
 */
struct GcrfPlace {
    math::Vector3<core::GCRF, physics::Distance> position;
    math::Vector3<core::GCRF, physics::Velocity> velocity;
};

/**
 * @brief Computed right ascension and declination.
 */
struct ApparentPlace {
    astrometry::RightAscension ra;
    astrometry::Declination dec;
};

struct Topocentric;

/**
 * @brief Whether @p obs comes from the Gaia sso_observation table, whose
 *        positions still carry the deflection by the Sun (Gaia data model:
 *        "not for relativistic light deflection").
 */
[[nodiscard]] bool is_gaia_astrometry(
    const observations::OpticalObservation& obs);

/** @brief Which corrections are applied to the computed directions. */
class CorrectionSwitches {
public:
    /**
     * @brief Enable/disable light-time correction
     */
    void set_light_time_correction(core::Switch correction) {
        light_time_correction_ = core::is_on(correction);
    }

    /**
     * @brief Enable/disable aberration correction
     */
    void set_aberration_correction(core::Switch correction) {
        aberration_correction_ = core::is_on(correction);
    }

    /**
     * @brief Enable/disable the solar light deflection of the computed position
     */
    void set_light_deflection(core::Switch correction) {
        light_deflection_ = core::is_on(correction);
    }

    /**
     * @brief Enable/disable the solar light deflection, for the asteroid at
     *        its finite distance, of the Gaia observations alone
     *        (is_gaia_astrometry()).
     */
    void set_gaia_light_deflection(core::Switch correction) {
        gaia_light_deflection_ = core::is_on(correction);
    }

    /**
     * @brief Radius [m] that puts the computed Gaia places at the photocentre
     *        of the asteroid (Photocentre.hpp); 0: at its centre.
     */
    void set_gaia_photocentre_radius(double radius_m) {
        gaia_photocentre_radius_m_ = radius_m;
    }

protected:
    // Correction flags
    // Observations are reduced against catalogue stars, which suffer the same
    // aberration and (nearly) the same deflection: the computed position must
    // be ASTROMETRIC. Both flags give the apparent place, for other uses.
    // Against JPL Horizons on (3830): 0.1 mas astrometric, 12 mas with the
    // full deflection applied to the asteroid.
    bool light_time_correction_ = true;
    bool aberration_correction_ = false;
    bool light_deflection_ = false;
    bool gaia_light_deflection_ = false;
    double gaia_photocentre_radius_m_ = 0.0;
};

/** @brief CorrectionSwitches with the setters that take a bool. */
template <typename Frame>
class ResidualCorrections : public CorrectionSwitches {
public:
    using CorrectionSwitches::set_aberration_correction;
    using CorrectionSwitches::set_gaia_light_deflection;
    using CorrectionSwitches::set_light_deflection;
    using CorrectionSwitches::set_light_time_correction;

    [[deprecated(
        "use set_light_time_correction(core::Switch); will be removed by "
        "2027-03-01")]]
    // uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
    void set_light_time_correction(bool enable) {
        set_light_time_correction(core::Switch{enable});
    }

    [[deprecated(
        "use set_aberration_correction(core::Switch); will be removed by "
        "2027-03-01")]]
    // uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
    void set_aberration_correction(bool enable) {
        set_aberration_correction(core::Switch{enable});
    }

    [[deprecated(
        "use set_light_deflection(core::Switch); will be removed by "
        "2027-03-01")]]
    // uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
    void set_light_deflection(bool enable) {
        set_light_deflection(core::Switch{enable});
    }

    [[deprecated(
        "use set_gaia_light_deflection(core::Switch); will be removed by "
        "2027-03-01")]]
    // uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
    void set_gaia_light_deflection(bool enable) {
        set_gaia_light_deflection(core::Switch{enable});
    }
};

/** @brief Places of observer and object at the time of an observation. */
template <typename Frame>
class ResidualGeometry : public ResidualCorrections<Frame> {
protected:
    using ResidualCorrections<Frame>::light_time_correction_;
    using ResidualCorrections<Frame>::aberration_correction_;
    using ResidualCorrections<Frame>::light_deflection_;
    using ResidualCorrections<Frame>::gaia_light_deflection_;
    using ResidualCorrections<Frame>::gaia_photocentre_radius_m_;

public:
    /**
     * @brief Constructor
     * @param ephemeris Planetary ephemeris for Earth position
     * @param propagator Orbit propagator (optional, for automatic propagation)
     */
    explicit ResidualGeometry(
        std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris,
        std::shared_ptr<astdyn::propagation::Propagator> propagator = nullptr);

    /**
     * @brief Get observer position at observation time
     *
     * @param obs Observation with time and observatory code
     * @return Observer position (heliocentric) [m] in GCRF, or nullopt if
     * failed
     */
    std::optional<math::Vector3<core::GCRF, physics::Distance>>
    get_observer_position(
        const astdyn::observations::OpticalObservation& obs) const;

    /**
     * @brief Get observer velocity at observation time
     *
     * @param obs Observation with time and observatory code
     * @return Observer velocity (heliocentric) [m/s] in GCRF, or nullopt if
     * failed
     */
    std::optional<math::Vector3<core::GCRF, physics::Velocity>>
    get_observer_velocity(
        const astdyn::observations::OpticalObservation& obs) const;

protected:
    /** @brief Observer position and velocity; nullopt if unavailable. */
    std::optional<GcrfPlace> observer_place(
        const astdyn::observations::OpticalObservation& obs) const;

    /**
     * @brief Object where it was when the observed light left it
     *        (light-time iteration), when the correction is on.
     */
    GcrfPlace retarded_place(const GcrfPlace& object, const GcrfPlace& observer,
                             time::EpochTDB t_obs) const;

    /**
     * @brief Topocentric direction in the frame @p obs is reduced to: for
     *        Gaia, towards the photocentre and bent by the Sun, when those
     *        corrections are on.
     */
    Eigen::Vector3d observed_direction(
        const astdyn::observations::OpticalObservation& obs,
        const Topocentric& topocentric, const GcrfPlace& observer) const;

    /**
     * @brief RA/Dec of a topocentric unit vector, with the optional light
     *        deflection and stellar aberration.
     */
    ApparentPlace apparent_place(const Eigen::Vector3d& direction,
                                 const GcrfPlace& observer) const;
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris_;
    std::shared_ptr<astdyn::propagation::Propagator> propagator_;
};

/**
 * @brief Residual calculator for orbit determination
 *
 * @tparam Frame Reference frame for integration
 */
template <typename Frame>
class ResidualCalculator : public ResidualGeometry<Frame> {
public:
    using ResidualGeometry<Frame>::ResidualGeometry;

protected:
    using ResidualGeometry<Frame>::observer_place;
    using ResidualGeometry<Frame>::retarded_place;
    using ResidualGeometry<Frame>::observed_direction;
    using ResidualGeometry<Frame>::apparent_place;
    using ResidualGeometry<Frame>::propagator_;

public:
    /**
     * @brief Compute residuals for all observations
     *
     * @param observations Optical observations
     * @param state Orbital state (Cartesian, heliocentric)
     * @return Vector of residuals
     */
    std::vector<ObservationResidual> compute_residuals(
        const std::vector<astdyn::observations::OpticalObservation>&
            observations,
        const physics::CartesianStateTyped<Frame>& state) const;

    /**
     * @brief Batch compute residuals using internal propagator efficiency.
     *
     * If a propagator is available, it uses the optimized propagate_ephemeris
     * path which is much faster than individual compute_residual calls.
     */
    std::vector<ObservationResidual> batch_compute(
        const std::vector<astdyn::observations::OpticalObservation>&
            observations,
        const physics::CartesianStateTyped<Frame>& state) const;

    /**
     * @brief Compute residual for single observation
     *
     * @param obs Single optical observation
     * @param state Orbital state at observation epoch
     * @return Residual, or nullopt if computation fails
     */
    std::optional<ObservationResidual> compute_residual(
        const astdyn::observations::OpticalObservation& obs,
        const physics::CartesianStateTyped<Frame>& state) const;

    /**
     * @brief Compute statistics from residuals
     *
     * @param residuals Vector of observation residuals
     * @param num_parameters Number of fitted parameters (usually 6)
     * @return Statistical summary
     */
    static ResidualStatistics compute_statistics(
        const std::vector<ObservationResidual>& residuals,
        int num_parameters = STATE_SIZE);

    /**
     * @brief Identify and mark outliers
     *
     * Uses iterative 3-sigma clipping.
     *
     * @param residuals Residuals to check (modified in place)
     * @param sigma_threshold Threshold for outlier detection (default 3.0)
     * @return Number of outliers found
     */
    static int identify_outliers(
        std::vector<ObservationResidual>& residuals,
        double sigma_threshold = RESIDUAL_OUTLIER_SIGMA);
};

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_ORBIT_DETERMINATION_RESIDUALS_HPP
