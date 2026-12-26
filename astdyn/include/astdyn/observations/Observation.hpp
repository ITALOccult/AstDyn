/**
 * @file Observation.hpp
 * @brief Astrometric observation data structures
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 *
 * Defines structures for various types of observations:
 * - Optical astrometry (RA/Dec, Alt/Az)
 * - Radar observations (range, Doppler)
 * - Photometry (magnitudes)
 *
 * Supports MPC and ADES formats.
 */

#ifndef ASTDYN_OBSERVATIONS_OBSERVATION_HPP
#define ASTDYN_OBSERVATIONS_OBSERVATION_HPP

#include "astdyn/observations/ObservationCodes.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/math/frame_algebra.hpp"
#include "astdyn/core/physics_types.hpp"
#include "astdyn/core/frame_tags.hpp"
#include <optional>

namespace astdyn {
namespace observations {

/**
 * @brief Type of observation
 */
enum class ObservationType {
    OPTICAL_RA_DEC,     ///< Optical astrometry in equatorial coordinates
    OPTICAL_AZ_EL,      ///< Optical astrometry in horizontal coordinates
    RADAR_RANGE,        ///< Radar ranging measurement
    RADAR_DOPPLER,      ///< Radar Doppler measurement
    RADAR_RANGE_RATE,   ///< Radar range-rate
    PHOTOMETRY,         ///< Photometric magnitude
    OCCULTATION,        ///< Stellar occultation timing
    SATELLITE_IMAGING,  ///< Space-based imaging
    ROVING_OBSERVER     ///< Roving observer (mobile telescope)
};

/// Object, station, time and place of an optical observation.
struct ObservedPlaceAndTime {
    // Identification
    std::string
        object_designation;  ///< Object designation (provisional, number, etc.)
    std::string
        observatory_code;  ///< MPC observatory code (e.g., "568" = Mauna Kea)

    // Time
    time::EpochUTC time =
        time::EpochUTC::from_mjd(0.0);  ///< Time of observation (UTC)

    // Astrometry
    astrometry::RightAscension ra;  ///< Right Ascension
    astrometry::Declination dec;    ///< Declination
};

/// Sigmas and brightness of an optical observation.
struct ObservationErrors {
    astrometry::Angle sigma_ra = astrometry::Angle::from_arcsec(
        DEFAULT_SIGMA_ARCSEC);  ///< RA uncertainty, σ_α*cos(δ)
    astrometry::Angle sigma_dec = astrometry::Angle::from_arcsec(
        DEFAULT_SIGMA_ARCSEC);  ///< Dec uncertainty

    // Photometry (optional)
    std::optional<double> magnitude;  ///< Apparent magnitude
    std::optional<char> mag_band;     ///< Magnitude band (V, R, etc.)
};

/// Catalogue, MPC notes and flags.
struct ObservationNotes {
    // Metadata
    CatalogCode catalog = CatalogCode::UNKNOWN;  ///< Star catalog used
    std::string note1;    ///< MPC note1 field (discovery, etc.)
    std::string note2;    ///< MPC note2 field (program code)

    // Quality flags
    bool is_discovery = false;  ///< Discovery observation flag
    bool is_offset = false;     ///< Offset observation (from nearby reference)
};

/// Observer in space, full covariance, AstDyS selection.
struct ObservationDetails {
    /// Geocentric position, GCRF, of a space-based observer (TESS, WISE, ...)
    /// or of a roving one (codes 247 and 270). Absent for the stations with
    /// coordinates in the MPC catalogue.
    /// TESS orbits out to ~375 000 km: reducing it from the geocentre would
    /// cost up to 0.5" on a main-belt asteroid.
    std::optional<math::Vector3<core::GCRF, physics::Distance>>
        space_observer_gcrf;

    /// Full covariance of (alpha*cos(delta), delta) [arcsec^2], when the two
    /// errors are correlated. Gaia's are: a transit measures along the scan to
    /// ~2 mas and across it to ~500 mas, a correlation of -0.99999 in (RA,
    /// Dec). Absent, the independent sigma_ra and sigma_dec apply.
    std::optional<Eigen::Matrix2d> radec_covariance_arcsec2;

    /// Astrometry selection flag of an OrbFit .rwo line (column "A": true =
    /// used by AstDyS's own fit, false = rejected). Absent for other formats.
    std::optional<bool> astdys_selected;
};

/// Groups of observations with shared errors (-1: none).
struct ObservationGroups {
    /// Block of the group weighting whose errors share one variance
    /// (DifferentialCorrectorSettings::block_variances); -1: none.
    int correlation_block = -1;

    /// TESS sector whose (RA, Dec) bias the fit estimates; -1: none.
    int bias_group = -1;

    /// Group left out together in the jackknife covariance (station and
    /// year, TESS by sector); -1: always kept.
    int jackknife_group = -1;
};

/**
 * @brief Optical astrometric observation
 *
 * Standard format for optical positional observations.
 * Coordinates can be equatorial (RA/Dec) or horizontal (Az/El).
 */
struct OpticalObservation : ObservedPlaceAndTime,
                            ObservationErrors,
                            ObservationNotes,
                            ObservationDetails,
                            ObservationGroups {
    /// MPC letter of the star catalogue of the reduction (' ': unknown).
    char catalog_letter = ' ';
    /// Catalogue bias already subtracted (FCCT14 from the .rwo), in
    /// RA*cos(Dec) and Dec [arcsec], so that another debiasing can undo it.
    double catalog_bias_ra_arcsec = 0.0;
    double catalog_bias_dec_arcsec = 0.0;

    /**
     * @brief Default constructor
     */
    OpticalObservation() = default;
};

/// Object, stations, time and kind of a radar measurement.
struct RadarSetup {
    // Identification
    std::string object_designation;
    std::string
        transmitter_code;  ///< Transmitting station (e.g., "251" = Arecibo)
    std::string receiver_code;  ///< Receiving station (can differ from TX)

    // Time
    time::EpochUTC time =
        time::EpochUTC::from_mjd(0.0);  ///< Time of observation

    // Measurement type
    ObservationType type =
        ObservationType::RADAR_RANGE;  ///< RADAR_RANGE, RADAR_DOPPLER, or
                                       ///< RADAR_RANGE_RATE
};

/// Range of a radar measurement.
struct RadarRange {
    // Range measurement
    std::optional<physics::Distance>
        range;  ///< Range [m] (round-trip time / 2c)
    std::optional<physics::Distance> sigma_range;  ///< Range uncertainty [m]
};

/// Doppler shift of a radar measurement.
struct RadarDoppler {
    // Doppler measurement
    std::optional<double> doppler;        ///< Doppler shift [Hz]
    std::optional<double> sigma_doppler;  ///< Doppler uncertainty [Hz]
};

/**
 * @brief Radar observation
 *
 * Range and/or Doppler measurements from radar facilities.
 */
struct RadarObservation : RadarSetup, RadarRange, RadarDoppler {
    // Range-rate measurement
    std::optional<physics::Velocity> range_rate;  ///< Range rate [m/s]
    std::optional<physics::Velocity>
        sigma_range_rate;  ///< Range rate uncertainty [m/s]

    // Frequency
    double frequency_mhz = 0.0;  ///< Radar frequency [MHz]

    /**
     * @brief Default constructor
     */
    RadarObservation() = default;
};

/// Object, station, time and magnitude.
struct PhotometricMeasurement {
    // Identification
    std::string object_designation;
    std::string observatory_code;

    // Time
    time::EpochUTC time =
        time::EpochUTC::from_mjd(0.0);  ///< Time of observation

    // Photometry
    double magnitude = 0.0;  ///< Apparent magnitude
    double sigma_magnitude =
        DEFAULT_SIGMA_MAGNITUDE;  ///< Magnitude uncertainty
    char band = 'V';              ///< Photometric band (U, B, V, R, I, etc.)
};

/**
 * @brief Photometric observation
 *
 * Brightness measurement without positional information.
 */
struct PhotometricObservation : PhotometricMeasurement {
    // Phase information (for lightcurve analysis)
    std::optional<double> phase_angle;            ///< Phase angle [degrees]
    std::optional<double> heliocentric_distance;  ///< r [m]
    std::optional<double> geocentric_distance;    ///< Δ [m]

    /**
     * @brief Default constructor
     */
    PhotometricObservation() = default;
};

/// Object and place of the observer of an occultation.
struct OccultationObserver {
    // Identification
    std::string object_designation;
    std::string observer_name;

    // Location (can be mobile)
    double longitude = 0.0;  ///< Observer longitude [radians]
    double latitude = 0.0;   ///< Observer latitude [radians]
    double altitude = 0.0;   ///< Observer altitude [m]
};

/// Times of an occultation.
struct OccultationTiming {
    // Timing
    time::EpochUTC time_start =
        time::EpochUTC::from_mjd(0.0);  ///< Immersion time
    time::EpochUTC time_end = time::EpochUTC::from_mjd(0.0);  ///< Emersion time
    double sigma_time =
        DEFAULT_SIGMA_TIMING_S;  ///< Timing uncertainty [seconds]
};

/**
 * @brief Occultation observation
 *
 * Timing of stellar occultation events.
 */
struct OccultationObservation : OccultationObserver, OccultationTiming {
    // Star information
    std::string star_designation;
    astrometry::RightAscension star_ra;  ///< Star RA
    astrometry::Declination star_dec;    ///< Star Dec

    /**
     * @brief Default constructor
     */
    OccultationObservation() = default;
};

/**
 * @brief Generic observation container
 *
 * Unified container that can hold any observation type.
 * Uses std::variant or discriminated union pattern.
 */
struct Observation {
    ObservationType type;

    // Storage for different observation types
    std::optional<OpticalObservation> optical;
    std::optional<RadarObservation> radar;
    std::optional<PhotometricObservation> photometric;
    std::optional<OccultationObservation> occultation;

    /**
     * @brief Get optical observation
     * @throw std::runtime_error if not optical type
     */
    const OpticalObservation& getOptical() const {
        if (!optical) throw std::runtime_error("Not an optical observation");
        return *optical;
    }

    /**
     * @brief Get radar observation
     * @throw std::runtime_error if not radar type
     */
    const RadarObservation& getRadar() const {
        if (!radar) throw std::runtime_error("Not a radar observation");
        return *radar;
    }

    /**
     * @brief Get time of observation (works for all types)
     */
    time::EpochUTC getEpoch() const {
        if (optical) return optical->time;
        if (radar) return radar->time;
        if (photometric) return photometric->time;
        if (occultation) return occultation->time_start;
        return time::EpochUTC::from_mjd(0.0);
    }

    /**
     * @brief Get observatory/observer code
     */
    std::string getObservatoryCode() const {
        if (optical) return optical->observatory_code;
        if (radar) return radar->transmitter_code;
        if (photometric) return photometric->observatory_code;
        return "";
    }
};

/**
 * @brief Collection of observations for a single object
 */
struct ObservationSet {
    std::string object_designation;
    std::vector<Observation> observations;

    /**
     * @brief Add an observation
     */
    void addObservation(const Observation& obs) { observations.push_back(obs); }

    /**
     * @brief Get number of observations
     */
    size_t size() const { return observations.size(); }

    /**
     * @brief Sort observations by time
     */
    void sortByTime();

    /**
     * @brief Get time span
     */
    time::TimeDuration getTimeSpan() const;

    /**
     * @brief Get optical observations only
     */
    std::vector<OpticalObservation> getOpticalObservations() const;

    /**
     * @brief Get radar observations only
     */
    std::vector<RadarObservation> getRadarObservations() const;
};

/**
 * @brief Convert MPC catalog code character to enum
 */
CatalogCode parseCatalogCode(char code);

/**
 * @brief Convert catalog enum to string
 */
std::string catalogCodeToString(CatalogCode code);

/**
 * @brief Convert observation type to string
 */
std::string observationTypeToString(ObservationType type);

}  // namespace observations
}  // namespace astdyn

#endif  // ASTDYN_OBSERVATIONS_OBSERVATION_HPP
