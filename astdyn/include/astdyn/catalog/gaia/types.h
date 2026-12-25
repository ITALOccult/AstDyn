#pragma once

#include "gaia_types_constants.h"
#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <vector>
#include <chrono>

namespace ioc {
namespace gaia {

/**
 * Gaia data release versions
 */
enum class GaiaRelease {
    DR2,   ///< Gaia Data Release 2 (2018)
    EDR3,  ///< Gaia Early Data Release 3 (2020)
    DR3    ///< Gaia Data Release 3 (2022)
};

/// Identifier, position and parallax of a Gaia star.
struct GaiaStarPosition {
    int64_t source_id = 0;  ///< Unique Gaia source identifier

    // Astrometric data (ICRS, Epoch 2016.0)
    double ra = 0.0;              ///< Right Ascension [degrees]
    double dec = 0.0;             ///< Declination [degrees]
    double parallax = 0.0;        ///< Parallax [mas]
    double parallax_error = 0.0;  ///< Parallax standard error [mas]
};

/// Proper motion, errors and parameters solved.
struct GaiaStarMotion {
    // Proper motion
    double pmra = 0.0;         ///< Proper motion in RA * cos(dec) [mas/yr]
    double pmdec = 0.0;        ///< Proper motion in Dec [mas/yr]
    double pmra_error = 0.0;   ///< PM RA standard error [mas/yr]
    double pmdec_error = 0.0;  ///< PM Dec standard error [mas/yr]

    // Position errors (ra_error is alpha* = ra*cos(dec), as Gaia publishes)
    double ra_error = 0.0;   ///< RA (alpha*) standard error [mas]
    double dec_error = 0.0;  ///< Dec standard error [mas]

    /// Astrometric solution size: 2 = position only, 5 = full, 6 =
    /// +pseudocolour. Correlations below are meaningful only when this is >= 5.
    int astrometric_params_solved = 0;
};

/// Correlations of the position in the Gaia solution.
struct GaiaStarPositionCorrelations {
    /// The ten Gaia correlation coefficients, dimensionless in [-1, 1], in the
    /// parameter order (alpha*, delta, parallax, pmra*, pmdec).
    double ra_dec_corr = 0.0;
    double ra_parallax_corr = 0.0;
    double ra_pmra_corr = 0.0;
    double ra_pmdec_corr = 0.0;
    double dec_parallax_corr = 0.0;
    double dec_pmra_corr = 0.0;
    double dec_pmdec_corr = 0.0;
};

/// Correlations of parallax and motion.
struct GaiaStarMotionCorrelations {
    double parallax_pmra_corr = 0.0;
    double parallax_pmdec_corr = 0.0;
    double pmra_pmdec_corr = 0.0;
};

/// Mean magnitudes and colour.
struct GaiaStarPhotometry {
    // Photometry
    double phot_g_mean_mag = 0.0;   ///< G-band mean magnitude [mag]
    double phot_bp_mean_mag = 0.0;  ///< BP-band mean magnitude [mag]
    double phot_rp_mean_mag = 0.0;  ///< RP-band mean magnitude [mag]
    double bp_rp = 0.0;             ///< BP-RP color [mag]
};

/// Quality indicators of the astrometric solution.
struct GaiaStarQuality {
    // Quality flags
    double astrometric_excess_noise = 0.0;
    double astrometric_chi2_al = 0.0;
    int visibility_periods_used = 0;
    double ruwe = 0.0;  ///< Renormalized Unit Weight Error
};

/**
 * Gaia star data structure
 * Contains all essential fields from Gaia DR3
 */
struct GaiaStar : GaiaStarPosition,
                  GaiaStarMotion,
                  GaiaStarPositionCorrelations,
                  GaiaStarMotionCorrelations,
                  GaiaStarPhotometry,
                  GaiaStarQuality {
    // Cross-match identifiers
    std::string sao_designation;     ///< SAO catalog designation
    std::string tycho2_designation;  ///< Tycho-2 catalog designation
    std::string hd_designation;      ///< Henry Draper catalog designation
    std::string hip_designation;     ///< Hipparcos catalog designation
    std::string common_name;         ///< Common star name (if available)

    // Constructor
    GaiaStar();

    // Utility methods
    [[deprecated("use checked(); will be removed by 2027-03-01")]]
    bool isValid() const;
    double getBpRpColor() const;
    std::string getDesignation() const;
    std::string getAllDesignations() const;  ///< Get all available designations

    /**
     * @brief Propaga posizione della stella usando il moto proprio
     * @param mjd Epoca target [MJD]
     * @return Stella con coordinate aggiornate all'epoca target
     */
    GaiaStar propagateToEpoch(double mjd) const;
};

/**
 * Equatorial coordinates (J2000.0)
 */
struct EquatorialCoordinates {
    double ra;   ///< Right Ascension [degrees]
    double dec;  ///< Declination [degrees]

    EquatorialCoordinates() : ra(0.0), dec(0.0) {}
    EquatorialCoordinates(double ra_, double dec_) : ra(ra_), dec(dec_) {}
};

/**
 * Julian Date representation
 */
struct JulianDate {
    double jd;  ///< Julian Date

    JulianDate() : jd(0.0) {}
    explicit JulianDate(double jd_) : jd(jd_) {}

    // Convert to/from calendar date
    static JulianDate fromCalendar(int year, int month, int day, double ut);
    void toCalendar(int& year, int& month, int& day, double& ut) const;

    // Epoch conversions
    static JulianDate J2000() { return JulianDate(type_constants::JD_J2000); }
    static JulianDate J2016() {
        return JulianDate(type_constants::JD_J2016);
    }  // Gaia DR3 epoch

    double toYears() const {
        return (jd - type_constants::JD_J2000) /
                   type_constants::DAYS_PER_JULIAN_YEAR +
               type_constants::YEAR_OF_J2000;
    }
};

/**
 * Query parameters for Gaia catalog searches
 */
struct QueryParams {
    double ra_center;      ///< Center RA [degrees]
    double dec_center;     ///< Center Dec [degrees]
    double radius;         ///< Search radius [degrees]
    double max_magnitude;  ///< Maximum G magnitude
    double min_parallax;   ///< Minimum parallax [mas], -1 = no limit

    QueryParams()
        : ra_center(0.0),
          dec_center(0.0),
          radius(1.0),
          max_magnitude(type_constants::DEFAULT_MAX_G_MAG),
          min_parallax(-1.0) {}
};

/**
 * Rectangular search region
 */
struct BoxRegion {
    double ra_min;   ///< Minimum RA [degrees]
    double ra_max;   ///< Maximum RA [degrees]
    double dec_min;  ///< Minimum Dec [degrees]
    double dec_max;  ///< Maximum Dec [degrees]

    BoxRegion() : ra_min(0.0), ra_max(0.0), dec_min(0.0), dec_max(0.0) {}
    BoxRegion(double ra_min_, double ra_max_, double dec_min_, double dec_max_)
        : ra_min(ra_min_),
          ra_max(ra_max_),
          dec_min(dec_min_),
          dec_max(dec_max_) {}
};

/**
 * A point on the celestial sphere (for corridor/polyline queries)
 */
struct CelestialPoint {
    double ra;   ///< Right Ascension [degrees]
    double dec;  ///< Declination [degrees]

    CelestialPoint() : ra(0.0), dec(0.0) {}
    CelestialPoint(double ra_, double dec_) : ra(ra_), dec(dec_) {}
};

struct CorridorQueryParams;
struct OrbitQueryParams;

/// The parameters, when the path has two points or more and width and
/// magnitude are positive.
std::optional<CorridorQueryParams> checked(const CorridorQueryParams& params);

/// The parameters, when the interval is not empty, the width is positive and
/// there is a polynomial.
std::optional<OrbitQueryParams> checked(const OrbitQueryParams& params);

/**
 * Parameters for corridor/polyline query
 * Searches for stars within a specified width along a path defined by multiple
 * points
 */
struct CorridorQueryParams {
    std::vector<CelestialPoint>
        path;      ///< Path defined by ordered points (at least 2)
    double width;  ///< Corridor half-width [degrees] (total width = 2 * width)
    double max_magnitude;  ///< Maximum G magnitude
    double min_parallax;   ///< Minimum parallax [mas], -1 = no limit
    size_t max_results;    ///< Maximum results (0 = no limit)
    size_t max_cones = 0;  ///< Max query cones (0 = default 200);
                           ///< oltre, allarga il raggio e rigenera

    CorridorQueryParams()
        : width(type_constants::DEFAULT_CORRIDOR_HALF_WIDTH_DEG),
          max_magnitude(type_constants::DEFAULT_MAX_G_MAG),
          min_parallax(-1.0),
          max_results(0),
          max_cones(0) {}

    /**
     * Parse corridor query from JSON string
     * Format:
     * {
     *   "path": [
     *     {"ra": 0.0, "dec": 0.0},
     *     {"ra": 10.0, "dec": 5.0},
     *     {"ra": 20.0, "dec": 10.0}
     *   ],
     *   "width": 0.5,
     *   "max_magnitude": 18.0,
     *   "min_parallax": -1,
     *   "max_results": 0
     * }
     */
    static CorridorQueryParams fromJSON(const std::string& json);

    /**
     * Serialize to JSON string
     */
    std::string toJSON() const;

    /**
     * Validate parameters
     */
    [[deprecated("use checked(); will be removed by 2027-03-01")]]
    // uses-cert: ignore[CTF-011] deprecated signature, removed by 2027-03-01
    bool isValid() const {
        return checked(*this).has_value();
    }

    /**
     * Get total path length in degrees (approximate great circle)
     */
    double getPathLength() const;
};

/**
 * Chebyshev Polynomial coefficients for orbit interpolation
 * Represents an orbit segment in RA/Dec over a specific time range
 */
struct ChebyshevPolynomial {
    double t_start;  ///< Start time of validity (JD or arbitrary units matching
                     ///< query range)
    double t_end;    ///< End time of validity
    std::vector<double>
        coeffs_ra;  ///< Chebyshev coefficients for Right Ascension
    std::vector<double> coeffs_dec;  ///< Chebyshev coefficients for Declination

    ChebyshevPolynomial() : t_start(0), t_end(0) {}
};

/**
 * Parameters for orbit query
 * Searches for stars along an orbit interpolated by Chebyshev polynomials
 */
struct OrbitQueryParams {
    double t_start;  ///< Query start time
    double t_end;    ///< Query end time
    std::vector<ChebyshevPolynomial>
        polynomials;       ///< List of polynomials covering the interval
    double width;          ///< Search width (radius) around the orbit [degrees]
    double max_magnitude;  ///< Maximum G magnitude
    double step_size;  ///< Step size for discretizing the orbit [same units as
                       ///< time] (0 = auto)
    size_t max_cones =
        0;  ///< Max query cones (0 = default 200); oltre, allarga il raggio

    OrbitQueryParams()
        : t_start(0),
          t_end(0),
          width(type_constants::DEFAULT_ORBIT_WIDTH_DEG),
          max_magnitude(type_constants::DEFAULT_MAX_G_MAG),
          step_size(0) {}

    [[deprecated("use checked(); will be removed by 2027-03-01")]]
    // uses-cert: ignore[CTF-011] deprecated signature, removed by 2027-03-01
    bool isValid() const {
        return checked(*this).has_value();
    }
};

/**
 * Cache statistics
 */
struct CacheStats {
    size_t total_tiles;      ///< Total HEALPix tiles
    size_t cached_tiles;     ///< Number of cached tiles
    size_t total_stars;      ///< Total cached stars
    size_t disk_size_bytes;  ///< Cache size on disk
    std::chrono::system_clock::time_point last_update;

    CacheStats()
        : total_tiles(0), cached_tiles(0), total_stars(0), disk_size_bytes(0) {}

    double getCoveragePercent() const {
        return total_tiles > 0
                   ? (type_constants::PERCENT * cached_tiles / total_tiles)
                   : 0.0;
    }
};

/**
 * Progress callback for async operations
 */
using ProgressCallback =
    std::function<void(int percent, const std::string& message)>;

/**
 * Error types for exception handling
 */
enum class ErrorCode {
    SUCCESS = 0,
    NETWORK_ERROR,
    TIMEOUT,
    PARSE_ERROR,
    INVALID_PARAMS,
    CACHE_ERROR,
    RATE_LIMIT_EXCEEDED,
    SERVICE_UNAVAILABLE
};

/**
 * Exception class for Gaia library errors
 */
class GaiaException : public std::exception {
public:
    GaiaException(ErrorCode code, const std::string& message)
        : code_(code), message_(message) {}

    const char* what() const noexcept override { return message_.c_str(); }
    ErrorCode code() const noexcept { return code_; }

private:
    ErrorCode code_;
    std::string message_;
};

// =============================================================================
// Utility Functions
// =============================================================================

/**
 * Convert string to GaiaRelease enum
 */
GaiaRelease stringToRelease(const std::string& str);

/**
 * Convert GaiaRelease enum to string
 */
std::string releaseToString(GaiaRelease release);

/**
 * Calculate angular distance between two coordinates (haversine formula)
 * @return Distance in degrees
 */
double angularDistance(const EquatorialCoordinates& c1,
                       const EquatorialCoordinates& c2);

/**
 * The star, when it has a source_id, a position on the sky, a plausible
 * magnitude and no negative parallax error.
 */
std::optional<GaiaStar> checked(const GaiaStar& star);

/**
 * The coordinates, when they are on the sky.
 */
std::optional<EquatorialCoordinates> checked(
    const EquatorialCoordinates& coord);

/**
 * The parameters, when radius, magnitude and centre are in their ranges.
 */
std::optional<QueryParams> checked(const QueryParams& params);

/**
 * The box, when its limits are on the sky and in order.
 */
std::optional<BoxRegion> checked(const BoxRegion& box);

/**
 * Validate coordinate ranges
 */
[[deprecated("use checked(); will be removed by 2027-03-01")]]
bool isValidCoordinate(const EquatorialCoordinates& coord);

/**
 * Validate query parameters
 */
[[deprecated("use checked(); will be removed by 2027-03-01")]]
bool isValidQueryParams(const QueryParams& params);

/**
 * Validate box region
 */
[[deprecated("use checked(); will be removed by 2027-03-01")]]
bool isValidBoxRegion(const BoxRegion& box);

}  // namespace gaia
}  // namespace ioc
