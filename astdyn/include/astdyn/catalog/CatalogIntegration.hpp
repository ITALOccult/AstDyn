/**
 * @file CatalogIntegration.hpp
 * @brief Bridge between AstDyn propagation types and astdyn::catalog queries
 *
 * Provides conversion utilities to build catalog queries from AstDyn's
 * typed orbit states, enabling end-to-end occultation candidate search:
 *
 *   KeplerianStateTyped → propagate → CartesianStateTyped[]
 *                       → make_orbit_query()
 *                       → GaiaDR3Catalog::query_orbit()
 *                       → Star[] (occultation candidates)
 */

#ifndef ASTDYN_CATALOG_INTEGRATION_HPP
#define ASTDYN_CATALOG_INTEGRATION_HPP

#include "astdyn/catalog/CatalogTypes.hpp"
#include <functional>
#include "astdyn/catalog/GaiaDR3Catalog.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/io/SPKReader.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/core/frame_tags.hpp"
#include <vector>

namespace astdyn {
struct AstDynConfig;
}

namespace astdyn::catalog {

// ============================================================================
// Star ↔ AstDyn type conversions
// ============================================================================

/**
 * @brief Convert a Star to an astrometry::SkyCoord at a given epoch.
 *
 * Applies proper motion correction, then constructs a typed SkyCoord
 * in the GCRF frame (= ICRS for stellar objects).
 *
 * @param star   Gaia DR3 star
 * @param epoch  Observation epoch (TDB)
 * @return Typed sky coordinate
 */
[[nodiscard]] astrometry::SkyCoord<core::GCRF> to_sky_coord(
    const Star& star, time::EpochTDB epoch);

// ============================================================================
// Orbit → OrbitQuery bridge
// ============================================================================

/**
 * @brief Build an OrbitQuery from a sequence of propagated Cartesian states.
 *
 * Converts heliocentric Cartesian states (GCRF) to geocentric RA/Dec sky
 * positions, fits Chebyshev polynomials segment-by-segment, and packages
 * the result into an OrbitQuery ready for GaiaDR3Catalog::query_orbit().
 *
 * The states must be evenly sampled in time (or at least monotonically
 * ordered). The Chebyshev approximation uses segments of ~segment_days days,
 * each fitted to degree chebyshev_degree.
 *
 * @param states          Propagated heliocentric Cartesian states (GCRF)
 * @param earth_states    Earth's Cartesian states at the same epochs (GCRF),
 *                        used to compute geocentric direction
 * @param t_start         Start of search window
 * @param t_end           End of search window
 * @param width_arcsec    Corridor half-width [arcsec] (default: 120 = 2')
 * @param max_magnitude   Faint magnitude limit (Gaia G)
 * @param segment_days    Duration of each Chebyshev segment [days]
 * @param chebyshev_degree Degree of the Chebyshev fit per segment
 * @return OrbitQuery ready for GaiaDR3Catalog::query_orbit()
 */
/// Window, corridor and Chebyshev segmentation of an orbit query.
struct OrbitQueryWindow {
    time::EpochTDB t_start;
    time::EpochTDB t_end;
    Angle width = Angle::from_arcsec(120.0);
    double max_magnitude = 18.0;
    double segment_days = 10.0;
    int chebyshev_degree = 12;
};

/// Time span of one Chebyshev segment and the degree of its polynomials.
struct ChebyshevFitSpan {
    time::EpochTDB center_epoch;  ///< centre of the segment (TDB)
    double duration_days;         ///< total length of the segment
    int degree = 12;              ///< polynomial degree
};

/// Query of the stars along the geocentric path of the body states.
[[nodiscard]] OrbitQuery make_orbit_query(
    const std::vector<physics::CartesianStateTyped<core::GCRF>>& states,
    const std::vector<physics::CartesianStateTyped<core::GCRF>>& earth_states,
    const OrbitQueryWindow& window);

/**
 * @brief Compute geocentric SkyCoord from heliocentric body and Earth
 * positions.
 */
[[nodiscard]] SkyCoord<core::GCRF> heliocentric_to_skycoord(
    const physics::CartesianStateTyped<core::GCRF>& body,
    const physics::CartesianStateTyped<core::GCRF>& earth) noexcept;

// ============================================================================
// Convenience: full pipeline in one call
// ============================================================================

/**
 * @brief Search for occultation candidates along a propagated orbit.
 *
 * End-to-end helper that:
 *  1. Converts the trajectory to geocentric RA/Dec
 *  2. Fits Chebyshev polynomials
 *  3. Queries the Gaia DR3 catalog
 *  4. Returns candidate stars with proper motion applied to the mid-epoch
 *
 * @param catalog         Initialized GaiaDR3Catalog instance
 * @param body_states     Propagated heliocentric states of the asteroid (GCRF)
 * @param earth_states    Propagated heliocentric states of the Earth (GCRF)
 * @param t_start         Start of observation window
 * @param t_end           End of observation window
 * @param width_arcsec    Corridor half-width [arcsec]
 * @param max_magnitude   Magnitude limit (Gaia G)
 * @return Candidate stars, proper-motion-corrected to the window mid-epoch
 */
[[nodiscard]] std::vector<Star> find_occultation_candidates(
    const GaiaDR3Catalog& catalog,
    const std::vector<physics::CartesianStateTyped<core::GCRF>>& body_states,
    const std::vector<physics::CartesianStateTyped<core::GCRF>>& earth_states,
    const OrbitQueryWindow& window);

/**
 * @brief Generate a Chebyshev polynomial approximation for an orbit centered at
 * a target epoch.
 *
 * Useful for high-performance interpolation of asteroid positions (geocentric
 * RA/Dec). Centered on a target epoch (e.g. midnight) with a specified duration
 * and degree.
 *
 * @param initial_elements Orbit at some epoch (will be propagated to window)
 * @param center_epoch     Target epoch for the center of the segment (TDB)
 * @param duration_days    Total time window duration [days]
 * @param cfg              AstDyn configuration for propagation
 * @param degree           Chebyshev polynomial degree (default: 12)
 * @return Chebyshev coefficients for geocentric RA and Dec
 */
/// Geocentric astrometric RA, Dec and distance of an orbit over a span.
[[nodiscard]] ChebyshevSegment fit_chebyshev(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial_elements,
    const ChebyshevFitSpan& span, const astdyn::AstDynConfig& cfg);

/**
 * @brief Generate a Chebyshev polynomial approximation for an SPK-based body.
 *
 * @param reader          Initialized SPKReader.
 * @param target_id       NAIF ID of the body.
 * @param span            Segment centre, length and degree.
 * @param cfg             Planetary ephemeris for the observer (Earth) and
 *                        the light deflection model.
 * @return Chebyshev coefficients for geocentric RA, Dec and Distance.
 */
[[nodiscard]] ChebyshevSegment fit_chebyshev_spk(
    astdyn::io::SPKReader& reader, int target_id, const ChebyshevFitSpan& span,
    const astdyn::AstDynConfig& cfg);

/**
 * @brief Fornisce la posizione eliocentrica di un corpo a un dato istante.
 *
 * @param et_tdb  istante in secondi da J2000 (TDB)
 * @return posizione eliocentrica in km, frame eclittico J2000
 *
 * Consente di adattare i polinomi per corpi la cui posizione non viene da un
 * kernel SPK: satelliti di asteroidi propagati sulla loro orbita mutua, orbite
 * fittate, o qualunque altra sorgente.
 */
using FornitorePosizione = std::function<Eigen::Vector3d(double et_tdb)>;

/**
 * @brief Adatta un segmento di Chebyshev per un corpo di cui si sa fornire la
 *        posizione, con la stessa riduzione astrometrica del caso SPK.
 *
 * Il fornitore viene interrogato all'istante di EMISSIONE della luce, quindi
 * gia' corretto per il tempo di percorrenza: l'iterazione e' interna.
 * La posizione della Terra viene dalle effemeridi planetarie di @p cfg
 * (quelle configurate, non un percorso predefinito).
 */
[[nodiscard]] ChebyshevSegment fit_chebyshev_da_posizione(
    const FornitorePosizione& posizione, const ChebyshevFitSpan& span,
    const astdyn::AstDynConfig& cfg);

/**
 * @brief Find stars along a specific Chebyshev segment corridor.
 *
 * @param catalog       Initialized Gaia catalog.
 * @param segment       The segment representing the asteroid path (RA/Dec).
 * @param width         Half-width of the corridor search.
 * @param max_magnitude Faint magnitude limit (Gaia G).
 * @return List of candidate stars.
 */
[[nodiscard]] std::vector<Star> find_stars_near_segment(
    const GaiaDR3Catalog& catalog, const ChebyshevSegment& segment, Angle width,
    double max_magnitude = 18.0);

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_INTEGRATION_HPP
