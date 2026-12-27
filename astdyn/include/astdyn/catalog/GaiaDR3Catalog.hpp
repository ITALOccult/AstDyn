/**
 * @file GaiaDR3Catalog.hpp
 * @brief Singleton interface to the Gaia DR3 local stellar catalog
 *
 * Wraps IOC_GaiaLib's UnifiedGaiaCatalog, exposing its functionality under
 * the astdyn::catalog namespace with AstDyn-compatible types.
 *
 * @note Requires local Gaia DR3 catalog data (~19 GB) at runtime.
 *
 * Usage:
 * @code
 *   // Initialize once at application startup
 *   GaiaDR3Catalog::initialize("/path/to/gaia_config.json");
 *
 *   auto& cat = GaiaDR3Catalog::instance();
 *   ConeQuery q;
 *   q.ra_deg = 123.45; q.dec_deg = -10.0; q.radius_arcsec = 60.0;
 *   auto stars = cat.query_cone(q);
 * @endcode
 */

#ifndef ASTDYN_CATALOG_GAIADR3CATALOG_HPP
#define ASTDYN_CATALOG_GAIADR3CATALOG_HPP

#include "astdyn/core/NonCopyable.hpp"
#include "astdyn/catalog/StellarCatalog.hpp"
#include <string>
#include <vector>
#include <optional>
#include <memory>
#include <stdexcept>

// Forward-declare the upstream type to avoid polluting the public header
namespace ioc::gaia {
class UnifiedGaiaCatalog;
}

namespace astdyn::catalog {

// ============================================================================
// Exceptions
// ============================================================================

struct CatalogError : std::runtime_error {
    explicit CatalogError(const std::string& msg) : std::runtime_error(msg) {}
};

struct CatalogNotInitialized : CatalogError {
    CatalogNotInitialized()
        : CatalogError(
              "GaiaDR3Catalog not initialized — call "
              "GaiaDR3Catalog::initialize() first") {}
};

// ============================================================================
// Statistics
// ============================================================================

struct CatalogStats {
    uint64_t total_queries = 0;
    uint64_t stars_returned = 0;
    double avg_query_ms = 0.0;
    double cache_hit_rate = 0.0;
    uint64_t cache_size_mb = 0;
};

// ============================================================================
// Astrometric error model (fetched online per event star, cached locally)
// ============================================================================

/// Errors of the Gaia five-parameter solution.
struct StarFiveParameterErrors {
    double ra_error_mas = 0.0;
    double dec_error_mas = 0.0;
    double parallax_error_mas = 0.0;
    double pmra_error_mas_yr = 0.0;
    double pmdec_error_mas_yr = 0.0;
    int astrometric_params_solved = 0;
};

/// Correlations of the position in the Gaia solution.
struct StarErrorPositionCorrelations {
    double ra_dec_corr = 0.0, ra_parallax_corr = 0.0, ra_pmra_corr = 0.0,
           ra_pmdec_corr = 0.0;
    double dec_parallax_corr = 0.0, dec_pmra_corr = 0.0, dec_pmdec_corr = 0.0;
};

/// The full Gaia astrometric uncertainty for one star: 5 formal errors plus
/// the 10 correlations. Populated from an online per-source_id query when the
/// local (geometry-only) catalogue lacks them, then cached on disk. ra_error
/// is alpha* (Gaia convention); correlations are meaningful only when
/// params_solved >= 5.
struct StarAstrometricErrors : StarFiveParameterErrors,
                               StarErrorPositionCorrelations {
    double parallax_pmra_corr = 0.0, parallax_pmdec_corr = 0.0,
           pmra_pmdec_corr = 0.0;
};

/// Gaia DR3 broad-band photometry of one star, in magnitudes.
struct StarPhotometry {
    double g_mag = 0.0;
    double bp_mag = 0.0;
    double rp_mag = 0.0;
};

// ============================================================================
// GaiaDR3Catalog — main API
// ============================================================================

/**
 * @brief State shared by the GaiaDR3Catalog layers: initialization flags
 * and diagnostics of the backing catalogue.
 */
class GaiaDR3CatalogBase : public StellarCatalog, private core::NonCopyable {
public:
    [[nodiscard]] bool is_initialized() const noexcept;

    /// True when the catalog was initialized from a fixed list of stars.
    [[nodiscard]] bool is_star_list() const noexcept;

    [[nodiscard]] CatalogStats statistics() const noexcept;
    void clear_cache() noexcept;


protected:
    GaiaDR3CatalogBase();
    ~GaiaDR3CatalogBase() override;

    struct Impl;
    std::unique_ptr<Impl> impl_;
};

/** @brief Stars found by their number in the historical catalogues. */
class GaiaDR3Designations : public GaiaDR3CatalogBase {
public:
    [[nodiscard]] std::optional<Star> by_hd(const std::string& hd_number) const;
    [[nodiscard]] std::optional<Star> by_hipparcos(
        const std::string& hip_number) const;
    [[nodiscard]] std::optional<Star> by_tycho2(
        const std::string& tycho2_id) const;
};

/**
 * @brief Designation lookups, error model and photometry of single stars;
 * base of GaiaDR3Catalog.
 */
class GaiaDR3StarData : public GaiaDR3Designations {
public:
    /**
     * @brief Full astrometric error model for one star (5 errors + 10 corr).
     *
     * The local catalogue carries geometry only. This consults a local SQLite
     * cache and, on a miss, fetches from the Gaia archive by source_id and
     * caches the result. One network query per previously-unseen star.
     *
     * @param source_id Gaia DR3 source identifier.
     * @return Errors if available (locally or online), std::nullopt if neither.
     */
    [[nodiscard]] std::optional<StarAstrometricErrors> fetch_astrometric_errors(
        int64_t source_id) const;

    /**
     * @brief Gaia G, BP and RP for one star.
     *
     * The local SQLite extract stores G only, but Occult4 and OccultWatcher
     * need colours for Johnson V and R. Same path as the errors: local cache
     * first, then one archive query by source_id. In off-line mode the archive
     * is never asked: a star missing from the cache gives std::nullopt.
     */
    [[nodiscard]] std::optional<StarPhotometry> fetch_photometry(
        int64_t source_id) const;

    /**
     * @brief Fills the photometry cache for many stars with ONE archive query.
     *
     * fetch_photometry asks the archive once per star: with dozens of events
     * the round trips dominate the run time. Calling this first makes every
     * later fetch_photometry a cache hit. Stars already cached are skipped.
     * Does nothing with a star list (is_star_list()) or in off-line mode.
     * @return Number of stars newly cached.
     */
    std::size_t prefetch_photometry(
        const std::vector<int64_t>& source_ids) const;

    /// As prefetch_photometry(), for fetch_astrometric_errors(): the archive
    /// takes about ten queries per minute, so one per star costs a search
    /// with dozens of events several minutes.
    std::size_t prefetch_astrometric_errors(
        const std::vector<int64_t>& source_ids) const;

    /// When the archive does not answer, after one more try, the data of the
    /// stars are not asked again for two minutes: a search ends without them
    /// instead of waiting star by star. A program that starts a new search
    /// within that time calls this to have the archive asked again.
    void retry_archive() const;

protected:
    GaiaDR3StarData() = default;
    ~GaiaDR3StarData() override = default;
};

/** @brief Stars found by region of the sky, identifier or name. */
class GaiaDR3Queries : public GaiaDR3StarData {
public:
    // -----------------------------------------------------------------------
    // Spatial queries
    // -----------------------------------------------------------------------

    /**
     * @brief Circular cone search around a sky position.
     * @param params  Center, radius, magnitude and parallax cuts.
     * @return Stars within the cone, sorted by G magnitude.
     */
    [[nodiscard]] std::vector<Star> query_cone(
        const ConeQuery& params) const override;

    /**
     * @brief Search along a polyline corridor on the sky.
     *
     * Suitable for searching stars near the apparent path of an asteroid
     * when the corridor is pre-computed externally.
     *
     * @param params  Path, half-width, magnitude limit.
     * @return Stars within the corridor.
     */
    [[nodiscard]] std::vector<Star> query_corridor(
        const CorridorQuery& params) const override;

    /**
     * @brief Search stars along a propagated orbit (Chebyshev representation).
     *
     * Use make_orbit_query() from CatalogIntegration.hpp to build an OrbitQuery
     * from AstDyn propagation output.
     *
     * @param params  Orbit segments + corridor width + magnitude limit.
     * @param progress Optional callback for progress reporting (async).
     * @return Stars within the orbit corridor over the time range.
     */
    [[nodiscard]] std::vector<Star> query_orbit(
        const OrbitQuery& params,
        ProgressCallback progress = nullptr) const override;

    // -----------------------------------------------------------------------
    // Direct lookups
    // -----------------------------------------------------------------------

    [[nodiscard]] std::optional<Star> by_source_id(
        int64_t source_id) const override;
    [[nodiscard]] std::optional<Star> by_name(
        const std::string& common_name) const override;
};

/**
 * @brief Thread-safe singleton interface to the Gaia DR3 local catalog.
 *
 * Backed by IOC_GaiaLib's UnifiedGaiaCatalog. Supports multiple catalog
 * backends (multifile HEALPix, SQLite, online ESA/VizieR) configured via JSON.
 */
class GaiaDR3Catalog : public GaiaDR3Queries {
public:
    // -----------------------------------------------------------------------
    // Lifecycle
    // -----------------------------------------------------------------------

    /**
     * @brief Initialize the catalog from a JSON configuration file.
     *
     * Must be called once before any query. Subsequent calls reconfigure.
     *
     * @param json_config_path Path to the IOC_GaiaLib JSON config file.
     * @throws CatalogError on failure to load or parse the catalog.
     */
    static void initialize(const std::string& json_config_path);

    /**
     * @brief Initialize the catalog with a fixed list of stars, held in memory.
     *
     * Used when the caller supplies the stars itself (ioccultcalc --star
     * <file.csv>): every query is answered from this list, by the same
     * corridor geometry as the full catalogue, and the error model and
     * photometry come from the list too, so no catalogue file and no network
     * access is ever needed.
     */
    static void initialize_from_stars(std::vector<Star> stars);

    /**
     * @brief Access the singleton instance.
     * @throws CatalogNotInitialized if initialize() was not called.
     */
    static GaiaDR3Catalog& instance();

    /**
     * @brief Release catalog resources. Safe to call multiple times.
     */
    static void shutdown() noexcept;

    ~GaiaDR3Catalog() override;

private:
    GaiaDR3Catalog();
};

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_GAIADR3CATALOG_HPP
