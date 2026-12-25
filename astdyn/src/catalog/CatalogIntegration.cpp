/// Bridges between orbits and star catalogue queries.

#include "astdyn/catalog/CatalogIntegration.hpp"

#include <Eigen/Dense>
#include <algorithm>
#include <stdexcept>

#include "CatalogIntegrationConstants.hpp"
#include "ChebyshevLeastSquares.hpp"
#include "ContinuousRa.hpp"

namespace astdyn::catalog {

namespace {

using namespace integration;
using GcrfStates = std::vector<physics::CartesianStateTyped<core::GCRF>>;

/// Geocentric RA and Dec [deg] of the body at each sample epoch [JD].
struct SkyTrack {
    std::vector<double> jd;
    std::vector<double> ra_deg;
    std::vector<double> dec_deg;
};

SkyTrack sky_track(const GcrfStates& states, const GcrfStates& earth_states) {
    const std::size_t N = states.size();
    SkyTrack track{std::vector<double>(N), std::vector<double>(N),
                   std::vector<double>(N)};
    for (std::size_t i = 0; i < N; ++i) {
        track.jd[i] = states[i].epoch.jd();
        auto sky = heliocentric_to_skycoord(states[i], earth_states[i]);
        track.ra_deg[i] = sky.ra().to_deg();
        track.dec_deg[i] = sky.dec().to_deg();
    }
    return track;
}

/// Samples inside [seg_start, seg_end], times normalised to [-1, 1].
SkyTrack segment_samples(const SkyTrack& track, double seg_start,
                         double seg_end) {
    SkyTrack pts;
    for (std::size_t i = 0; i < track.jd.size(); ++i) {
        const double jd = track.jd[i];
        if (jd < seg_start || jd > seg_end) continue;
        pts.jd.push_back(2.0 * (jd - seg_start) / (seg_end - seg_start) - 1.0);
        pts.ra_deg.push_back(track.ra_deg[i]);
        pts.dec_deg.push_back(track.dec_deg[i]);
    }
    make_ra_continuous(pts.ra_deg);
    return pts;
}

/// Segment from @p start_jd to @p end_jd through the samples @p points.
ChebyshevSegment segment_through(const SkyTrack& points, double start_jd,
                                 double end_jd, int degree) {
    ChebyshevSegment seg;
    seg.t_start = start_jd;
    seg.t_end = end_jd;
    seg.ra_coeffs = cheby_fit(points.jd, points.ra_deg, degree);
    seg.dec_coeffs = cheby_fit(points.jd, points.dec_deg, degree);
    return seg;
}

std::vector<ChebyshevSegment> track_segments(const SkyTrack& track,
                                             const OrbitQueryWindow& window) {
    std::vector<ChebyshevSegment> segments;
    const double jd1 = window.t_end.jd();
    double seg_start = window.t_start.jd();
    while (seg_start < jd1) {
        double seg_end = std::min(seg_start + window.segment_days, jd1);
        const SkyTrack pts = segment_samples(track, seg_start, seg_end);
        if (pts.jd.size() >= MIN_SEGMENT_SAMPLES)
            segments.push_back(segment_through(pts, seg_start, seg_end,
                                               window.chebyshev_degree));
        seg_start = seg_end;
    }
    return segments;
}

/// Moves @p star to its place at @p epoch.
static void move_to_epoch(Star& star, const time::EpochTDB& epoch) {
    const auto sky = star.predict_at(epoch);
    star.ra = sky.ra();
    star.dec = sky.dec();
}

}  // namespace

astrometry::SkyCoord<core::GCRF> to_sky_coord(const Star& star,
                                              time::EpochTDB epoch) {
    return star.predict_at(epoch);
}

SkyCoord<core::GCRF> heliocentric_to_skycoord(
    const physics::CartesianStateTyped<core::GCRF>& body,
    const physics::CartesianStateTyped<core::GCRF>& earth) noexcept {
    Eigen::Vector3d rho_vec =
        body.position.to_eigen_si() - earth.position.to_eigen_si();
    Distance rho = Distance::from_si(rho_vec.norm());
    if (rho.to_m() < MIN_GEOCENTRIC_DISTANCE_M)
        return SkyCoord<core::GCRF>::from_vector(
            math::Vector3<core::GCRF, Distance>());
    return SkyCoord<core::GCRF>::from_vector(
        math::Vector3<core::GCRF, Distance>::from_si(rho_vec.x(), rho_vec.y(),
                                                     rho_vec.z()));
}

OrbitQuery make_orbit_query(const GcrfStates& states,
                            const GcrfStates& earth_states,
                            const OrbitQueryWindow& window) {
    if (states.size() != earth_states.size() || states.empty()) {
        throw std::invalid_argument(
            "make_orbit_query: states and earth_states must be non-empty and "
            "same size");
    }
    OrbitQuery q;
    q.t_start = window.t_start;
    q.t_end = window.t_end;
    q.segments = track_segments(sky_track(states, earth_states), window);
    q.width = window.width;
    q.max_magnitude = window.max_magnitude;
    q.step_days = window.segment_days / std::max(window.chebyshev_degree, 1);
    return q;
}

// Proper motion is applied to the centre of the window.
std::vector<Star> find_occultation_candidates(const GaiaDR3Catalog& catalog,
                                              const GcrfStates& body_states,
                                              const GcrfStates& earth_states,
                                              const OrbitQueryWindow& window) {
    std::vector<Star> candidates = catalog.query_orbit(
        make_orbit_query(body_states, earth_states, window));
    const time::EpochTDB mid_epoch = time::EpochTDB::from_jd(
        (window.t_start.jd() + window.t_end.jd()) / 2.0);
    for (auto& star : candidates) move_to_epoch(star, mid_epoch);
    return candidates;
}

std::vector<Star> find_stars_near_segment(const GaiaDR3Catalog& catalog,
                                          const ChebyshevSegment& segment,
                                          Angle width, double max_magnitude) {
    OrbitQuery oq;
    oq.t_start = time::EpochTDB::from_jd(segment.t_start);
    oq.t_end = time::EpochTDB::from_jd(segment.t_end);
    oq.segments = {segment};
    oq.width = width;
    oq.max_magnitude = max_magnitude;
    oq.step_days = SEGMENT_SEARCH_STEP_DAYS;
    return catalog.query_orbit(oq);
}

}  // namespace astdyn::catalog
