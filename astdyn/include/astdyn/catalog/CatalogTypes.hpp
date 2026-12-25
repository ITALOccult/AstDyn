/**
 * @file CatalogTypes.hpp
 * @brief Core types for the astdyn::catalog stellar catalog module
 *
 * Defines the public data types used for stellar catalog queries.
 * The underlying implementation uses the Gaia DR3 catalog via IOC_GaiaLib.
 */

#ifndef ASTDYN_CATALOG_TYPES_HPP
#define ASTDYN_CATALOG_TYPES_HPP

#include <cstdint>
#include <string>
#include <vector>
#include <optional>
#include <functional>
#include <tuple>

#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/catalog/CatalogLimits.hpp"
#include "astdyn/time/TimeScale.hpp"
#include "astdyn/core/frame_tags.hpp"

namespace astdyn::catalog {

using namespace astdyn::astrometry;

// ============================================================================
// Module-local constants
// ============================================================================
namespace constants {
inline constexpr double AU_PER_PARSEC = PARSEC_IN_AU;  ///< 1 pc in AU
}

// ============================================================================
// Star — Gaia DR3 stellar record
// ============================================================================

/**
 * @brief A single star record from the Gaia DR3 catalog.
 *
 * Positional data is in the ICRS frame (== GCRF for stellar objects).
 * Proper motions are given at the Gaia reference epoch J2016.0.
 */
/**
 * @brief What a star file may say beyond gaia_source: the size of the star,
 * its multiplicity flags and its radial velocity. Every field is optional:
 * absent means "not given", never zero.
 */
struct StarSize {
    std::optional<double> diameter_mas;        ///< column diameter_mas
    std::optional<double> diameter_error_mas;  ///< column diameter_error_mas
    std::optional<double> radius_flame;        ///< Gaia DR3, solar radii
    std::optional<double> radius_gspphot;      ///< Gaia DR3, solar radii
};

/// Gaia DR3 flags of a star that may not be single.
struct StarMultiplicity {
    /// gaia_source.non_single_star: 0 single, > 0 in a DR3 NSS table.
    std::optional<int> non_single_star;
    /// gaia_source.duplicated_source: two detections merged into one.
    std::optional<bool> duplicated_source;
};

/// Optional columns of a star file (see StarSize, StarMultiplicity).
struct StarDetails {
    StarSize size;
    StarMultiplicity multiplicity;
    std::optional<double> radial_velocity_km_s;
    std::optional<double> radial_velocity_error_km_s;
};

/// Identifiers of a star in the catalogues.
struct StarNames {
    // --- Identification ---
    int64_t source_id = 0;           ///< Gaia DR3 source identifier
    std::string common_name;         ///< IAU common name (if assigned)
    std::string hd_designation;      ///< Henry Draper catalog number
    std::string hip_designation;     ///< Hipparcos catalog number
    std::string tycho2_designation;  ///< Tycho-2 designation
    std::string sao_designation;     ///< SAO catalog number
};

/// Position and parallax of a star, with their errors.
struct StarPosition {
    // --- Astrometry (ICRS, epoch J2016.0) ---
    RightAscension ra;  ///< Right Ascension
    Declination dec;    ///< Declination
    /// Position uncertainties [mas]. Gaia's ra_error is already in the alpha*
    /// sense. Zero means "not populated by the catalogue reader", not "exact".
    double ra_error_mas = 0.0;
    double dec_error_mas = 0.0;
    Parallax parallax;  ///< Parallax (mas)
    double parallax_error_mas = 0.0;
};

/// Proper motion of a star and parameters of its solution.
struct StarMotion {
    ProperMotion pm_ra_cosdec;  ///< Proper motion in RA * cos(dec)
    ProperMotion pm_dec;        ///< Proper motion in Dec
    double pmra_error_mas_yr = 0.0;
    double pmdec_error_mas_yr = 0.0;

    /// Number of astrometric parameters solved for by Gaia:
    ///   2 = position only -- NO parallax, NO proper motion, NO correlations
    ///   5 = full five-parameter solution
    ///   6 = five-parameter plus pseudocolour
    /// This is the honest flag for whether the fields below mean anything: a
    /// correlation of 0.0 from a 2-parameter source is not "uncorrelated", it
    /// is "never measured", and the two must not be confused.
    int astrometric_params_solved = 0;
};

/// Correlations of the position in the Gaia solution.
struct StarPositionCorrelations {
    /// The ten Gaia correlation coefficients, dimensionless, in [-1, 1], in the
    /// parameter order (alpha*, delta, parallax, pmra*, pmdec). Gaia publishes
    /// all ten precisely because ignoring them misstates the error ellipse;
    /// they are only meaningful when astrometric_params_solved >= 5.
    double ra_dec_corr = 0.0;
    double ra_parallax_corr = 0.0;
    double ra_pmra_corr = 0.0;
    double ra_pmdec_corr = 0.0;
    double dec_parallax_corr = 0.0;
    double dec_pmra_corr = 0.0;
    double dec_pmdec_corr = 0.0;
};

/// Correlations of parallax and motion.
struct StarMotionCorrelations {
    double parallax_pmra_corr = 0.0;
    double parallax_pmdec_corr = 0.0;
    double pmra_pmdec_corr = 0.0;
};

/// Gaia magnitudes and colour.
struct StarMagnitudes {
    // --- Photometry ---
    double g_mag = MISSING_MAGNITUDE;   ///< Gaia G-band magnitude
    double bp_mag = MISSING_MAGNITUDE;  ///< Gaia BP-band magnitude
    double rp_mag = MISSING_MAGNITUDE;  ///< Gaia RP-band magnitude
    double bp_rp = 0.0;                 ///< BP-RP color index
};

struct Star : StarNames,
              StarPosition,
              StarMotion,
              StarPositionCorrelations,
              StarMotionCorrelations,
              StarMagnitudes {
    // --- Quality ---
    double ruwe = 0.0;  ///< Renormalised unit weight error
    double astrometric_excess_noise = 0.0;

    /// Apparent (angular) diameter of the star [mas]; 0 when unknown.
    double angular_diameter_mas = 0.0;

    /// Optional columns of the star file: size, multiplicity, velocity.
    StarDetails details;

    /// Predict star position at a specific TDB epoch (proper motion + annual
    /// parallax)
    [[nodiscard]] SkyCoord<core::GCRF> predict_at(
        time::EpochTDB target_time,
        const std::optional<Eigen::Vector3d>& observer_pos_ssb_m =
            std::nullopt) const;

    [[nodiscard]] bool has_parallax() const noexcept {
        return parallax.to_mas() > 0.0;
    }
    [[nodiscard]] bool has_proper_motion() const noexcept {
        return pm_ra_cosdec.to_mas_yr() != 0.0 || pm_dec.to_mas_yr() != 0.0;
    }
};

// ============================================================================
// Query parameter structs
// ============================================================================

/**
 * @brief Parameters for a circular cone search.
 */
struct ConeQuery {
    RightAscension ra;                             ///< Center RA
    Declination dec;                               ///< Center Dec
    Angle radius;                                  ///< Search radius
    double max_magnitude = DEFAULT_FAINT_LIMIT_G;  ///< Faint limit (Gaia G)
    Parallax min_parallax;                         ///< Optional parallax cut
};

/**
 * @brief A point on the sky, used to define a corridor path.
 */
struct SkyPoint {
    double ra_deg = 0.0;   ///< Right Ascension [deg]
    double dec_deg = 0.0;  ///< Declination [deg]
};

/**
 * @brief Parameters for a corridor search along a polyline path.
 *
 * Useful for searching stars along the projected path of a solar system body.
 */
struct CorridorQuery {
    std::vector<SkyCoord<core::GCRF>> path;  ///< Ordered sky positions
    Angle width;                             ///< Half-width of corridor
    double max_magnitude =
        DEFAULT_FAINT_LIMIT_G;  ///< Faint magnitude limit (Gaia G)
    Parallax min_parallax;      ///< Optional parallax cut
    size_t max_results =
        DEFAULT_CORRIDOR_MAX_RESULTS;  ///< Maximum number of returned stars
};

/// Chebyshev polynomials T_k and their derivatives U_k at one point.
struct ChebyshevBasis {
    std::vector<double> values;
    std::vector<double> rates;
};

/// The first @p n (at least 2) polynomials and derivatives at @p tau.
inline ChebyshevBasis chebyshev_basis(size_t n, double tau) {
    ChebyshevBasis basis{std::vector<double>(n), std::vector<double>(n)};
    auto& [T, U] = basis;
    T[0] = 1.0;
    U[0] = 0.0;
    T[1] = tau;
    U[1] = 1.0;
    for (size_t k = 2; k < n; ++k) {
        T[k] = 2.0 * tau * T[k - 1] - T[k - 2];
        U[k] = 2.0 * tau * U[k - 1] - U[k - 2] + 2.0 * T[k - 1];
    }
    return basis;
}

/**
 * @brief Value and time derivative of a Chebyshev series at @p tau.
 *
 * T_0 = 1, T_1 = x, T_n = 2xT_{n-1} - T_{n-2}; U holds dT/dtau, with
 * U_n = 2xU_{n-1} - U_{n-2} + 2T_{n-1}. The derivative is scaled by
 * @p dtau_dt.
 */
inline std::pair<double, double> chebyshev_value_and_rate(
    const std::vector<double>& cs, double tau, double dtau_dt) {
    if (cs.empty()) return {0.0, 0.0};
    if (cs.size() == 1) return {cs[0], 0.0};
    const ChebyshevBasis basis = chebyshev_basis(cs.size(), tau);
    double p = 0.0, v = 0.0;
    for (size_t k = 0; k < cs.size(); ++k) {
        p += cs[k] * basis.values[k];
        v += cs[k] * basis.rates[k];
    }
    return {p, v * dtau_dt};
}

/**
 * @brief Chebyshev polynomial representing RA or Dec as a function of time.
 *
 * Covers the interval [t_start, t_end] (Julian Date, TDB).
 * The polynomial is evaluated as:
 *   f(t) = sum_k coeffs[k] * T_k(tau),
 *   tau = 2*(t - t_start)/(t_end - t_start) - 1
 */
struct ChebyshevSegment {
    double t_start = 0.0;            ///< Segment start [JD TDB]
    double t_end = 0.0;              ///< Segment end   [JD TDB]
    std::vector<double> ra_coeffs;   ///< Chebyshev coefficients for RA [deg]
    std::vector<double> dec_coeffs;  ///< Chebyshev coefficients for Dec [deg]
    std::vector<double>
        dist_coeffs;  ///< Chebyshev coefficients for Distance [AU]

    /**
     * @brief Evaluate polynomial at specific JD.
     * @param jd Julian Date [TDB]
     * @return tuple of RA (deg), Dec (deg), and Distance (AU).
     */
    [[nodiscard]] std::tuple<double, double, double> evaluate_all(
        double jd) const {
        auto [pos, vel] = evaluate_full(jd);
        return pos;
    }

    /**
     * @brief Evaluate polynomial and its derivative (velocity) at specific JD.
     *
     * @param jd Julian Date [TDB]
     * @return pair of tuples: (RA deg, Dec deg, Dist AU), (vRA deg/day, vDec
     * deg/day, vDist AU/day)
     */
    [[nodiscard]] std::pair<std::tuple<double, double, double>,
                            std::tuple<double, double, double>>
    evaluate_full(double jd) const {
        if (ra_coeffs.empty() || dec_coeffs.empty()) {
            return {{0, 0, 0}, {0, 0, 0}};
        }
        const auto ra = value_and_rate(ra_coeffs, jd);
        const auto dec = value_and_rate(dec_coeffs, jd);
        const auto dist = dist_coeffs.empty()
                              ? std::make_pair(DEFAULT_SEGMENT_DISTANCE_AU, 0.0)
                              : value_and_rate(dist_coeffs, jd);
        return {{ra.first, dec.first, dist.first},
                {ra.second, dec.second, dist.second}};
    }

    /// Value and derivative per day at @p jd of the polynomial @p coeffs of
    /// this segment.
    [[nodiscard]] std::pair<double, double> value_and_rate(
        const std::vector<double>& coeffs, double jd) const {
        const double dt = t_end - t_start;
        const double tau = (2.0 * jd - (t_end + t_start)) / dt;
        return chebyshev_value_and_rate(coeffs, tau, 2.0 / dt);
    }

    /// Backwards compatibility for RA/Dec only
    [[nodiscard]] std::pair<double, double> evaluate(double jd) const {
        auto [ra, dec, r] = evaluate_all(jd);
        return {ra, dec};
    }
};

/**
 * @brief Parameters for searching stars along a propagated orbit.
 *
 * The orbit is represented as a set of Chebyshev segments covering the full
 * time interval. Build this with make_orbit_query() in CatalogIntegration.hpp.
 */
struct OrbitQuery {
    time::EpochTDB t_start;  ///< Search window start
    time::EpochTDB t_end;    ///< Search window end
    std::vector<ChebyshevSegment>
        segments;  ///< Chebyshev approximation of the orbit
    Angle width;   ///< Corridor half-width
    double max_magnitude =
        DEFAULT_FAINT_LIMIT_G;  ///< Faint magnitude limit (Gaia G)
    double step_days = 1.0;  ///< Discretisation step for orbit sampling [days]
};

// ============================================================================
// Progress callback
// ============================================================================

using ProgressCallback =
    std::function<void(double fraction, const std::string& message)>;

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_TYPES_HPP
