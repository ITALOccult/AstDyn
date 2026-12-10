#pragma once
/**
 * @file Search.hpp
 * @brief Phases 6-9 of the occultation pipeline: search, uncertainty, filters, path.
 *
 * Phase 6, find_occultations(): for every body of a BodySet, closest
 * approaches to the stars of the catalogue and the geometry on the
 * fundamental plane (Bessel), with the filters of SearchSettings applied
 * during the search: star magnitude, magnitude drop, duration, diameter,
 * Sun altitude, Moon distance and phase, object altitude, Gaia RUWE,
 * shadow distance and distance from an observer.
 *
 * Phase 7, apply_uncertainty(): the orbit covariance propagated to the event
 * and projected on the sky and across the path (1-sigma ellipse, cross-track
 * uncertainty, nonlinearity index).
 *
 * Phase 8, filter_near_observer(): keeps the events whose path centre is near
 * a site; filter_observable(): keeps the events visible somewhere at night.
 *
 * Phase 9, compute_shadow_path(): centre line, shadow limits and 1-sigma
 * limits on the Earth.
 *
 * @code
 * using namespace astdyn::pipeline;
 * SearchSettings settings;
 * settings.max_mag_star = 16.0;
 * auto events = find_occultations(bodies, settings, session.engine());
 * apply_uncertainty(events, bodies, std::nullopt, session.engine());
 * for (const auto& event : events)
 *     auto path = compute_shadow_path(event, bodies.find(event.asteroid_id)->physics.diameter_km,
 *                                     session.planetary_ephemeris());
 * @endcode
 */

#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/astrometry/OccultationMapper.hpp"
#include "astdyn/pipeline/BodySet.hpp"

#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace astdyn::pipeline {

/// One star occulted by one body: who, which star, and the event geometry.
using Candidate = astrometry::OccultationCandidate;
/// Search limits and filters (see the field comments in OccultationLogic.hpp).
using SearchSettings = astrometry::OccultationConfig;
/// Geographic description of an event: centre line, limits, time markers.
using ShadowPath = astrometry::OccultationPath;

/**
 * @brief Occultations by the bodies of @p bodies within its time window.
 *
 * Bodies whose diameter falls outside the settings' diameter limits are
 * skipped. Events come back in no particular order.
 */
[[nodiscard]] std::vector<Candidate> find_occultations(BodySet& bodies, const SearchSettings& settings,
                                                       AstDynEngine& engine);

/**
 * @brief Occultations by a system of bodies read directly from an SPK kernel.
 *
 * For a binary or multiple system with a published kernel: each body of the
 * system that passes in front of the same star gives one Candidate.
 */
[[nodiscard]] std::vector<Candidate> find_spk_system_occultations(const std::vector<std::string>& naif_ids,
                                                                  const std::string& kernel_file,
                                                                  const TimeWindow& window,
                                                                  const SearchSettings& settings,
                                                                  AstDynEngine& engine);

/// A covariance to use for bodies that brought none of their own.
struct FallbackCovariance {
    astdyn::Matrix6d covariance_au_day;
    /// The state the covariance belongs to; absent: each body's own initial state.
    std::optional<CartesianState> state;
};

/**
 * @brief Reads a covariance file: an AstDyS .eq1 (state and covariance) or a
 *        plain 6x6 Cartesian matrix in AU and AU/day (io::CovarianceIO::read_file).
 */
[[nodiscard]] FallbackCovariance read_covariance_file(const std::string& path);

/**
 * @brief Fills the uncertainty fields of each candidate's params.
 *
 * Each body's own covariance (from its .eq1 or fit) is used when it has one,
 * otherwise @p fallback. Candidates with neither are left untouched: their
 * err_major stays 0, which the export writes as "Star+Assumed".
 */
void apply_uncertainty(std::vector<Candidate>& candidates, const BodySet& bodies,
                       const std::optional<FallbackCovariance>& fallback, AstDynEngine& engine);

/// Default radius of filter_near_observer(): about 2800 km on the ground.
inline constexpr double kDefaultObserverRadiusDeg = 25.0;

/// Candidates whose path centre lies within @p radius_deg (great circle) of the site.
[[nodiscard]] std::vector<Candidate> filter_near_observer(const std::vector<Candidate>& candidates,
                                                          double latitude_deg, double longitude_deg,
                                                          double radius_deg = kDefaultObserverRadiusDeg);

/// Darkness and star-height limits of filter_observable() (Sun below -12 deg, star above 10 deg).
using VisibilityLimits = astrometry::VisibilityLimits;

/**
 * @brief Keeps the events with a point of the central line, within half an hour
 *        of the TCA, where the Sun is below @p limits.max_sun_altitude_deg and the
 *        star above @p limits.min_star_altitude_deg.
 *
 * Altitudes use the Earth rotation angle only (a few tenths of a degree), enough
 * for a twilight cut. Without it a search on (4337) returned six daytime paths
 * as its first events.
 * @param planetary_ephemeris from Session::planetary_ephemeris(); null: analytic Sun.
 */
[[nodiscard]] std::vector<Candidate> filter_observable(
    const std::vector<Candidate>& candidates,
    std::shared_ptr<ephemeris::PlanetaryEphemeris> planetary_ephemeris,
    const VisibilityLimits& limits = {});

/// Keeps only the events on the Gaia star @p source_id.
[[nodiscard]] std::vector<Candidate> keep_star(const std::vector<Candidate>& candidates,
                                               const std::string& source_id);

/**
 * @brief Ground track of the shadow of a body @p diameter_km wide.
 * @param planetary_ephemeris from Session::planetary_ephemeris().
 */
[[nodiscard]] ShadowPath compute_shadow_path(const Candidate& candidate, double diameter_km,
                                             std::shared_ptr<ephemeris::PlanetaryEphemeris> planetary_ephemeris);

} // namespace astdyn::pipeline
