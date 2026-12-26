#include "astdyn/astrometry/ClosestApproachFinder.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <optional>
#include <vector>

#include "ClosestApproachBrent.hpp"
#include "ClosestApproachConstants.hpp"
#include "ClosestApproachGeometry.hpp"
#include "astdyn/core/Constants.hpp"

namespace astdyn::astrometry {

namespace {

using namespace close_approach::closest;
using Results = std::vector<ClosestApproachResult>;

constexpr double DEG_TO_RAD = constants::DEG_TO_RAD;
constexpr double RAD_TO_DEG = 1.0 / constants::DEG_TO_RAD;

/// Time [JD], separation [rad] and its rate [rad/day].
struct Sample {
    double jd, theta, dtheta;
};

// A minimum: the rate goes from negative to positive, and at least one
// end is within PREFILTER_FACTOR x max_sep.
bool brackets_minimum(const Sample& s0, const Sample& s1, Angle max_sep) {
    if (s0.dtheta * s1.dtheta >= 0.0) return false;
    if (s0.dtheta >= 0.0) return false;
    return !(s0.theta > max_sep.to_rad() * PREFILTER_FACTOR &&
             s1.theta > max_sep.to_rad() * PREFILTER_FACTOR);
}

/// The separation and its rate at @p jd.
template <typename SeparationRate>
Sample sample_at(SeparationRate separation_rate, double jd) {
    const auto [theta, dtheta] = separation_rate(jd);
    return {jd, theta, dtheta};
}

// n_coarse evenly spaced samples of the separation and its rate in t1..t2.
template <typename SeparationRate>
std::vector<Sample> coarse_samples(const ApproachSearch& search,
                                   SeparationRate separation_rate) {
    const int n_coarse = std::max(search.n_coarse, MIN_COARSE_SAMPLES);
    const double dt =
        (search.t2.jd() - search.t1.jd()) / static_cast<double>(n_coarse - 1);
    std::vector<Sample> samples;
    samples.reserve(n_coarse);
    for (int i = 0; i < n_coarse; ++i)
        samples.push_back(sample_at(separation_rate, search.t1.jd() + i * dt));
    return samples;
}

// The part of search inside seg, with its share of the coarse samples;
// nothing when they do not overlap.
std::optional<ApproachSearch> search_in(const catalog::ChebyshevSegment& seg,
                                        const ApproachSearch& search) {
    double seg_start = std::max(seg.t_start, search.t1.jd());
    double seg_end = std::min(seg.t_end, search.t2.jd());
    if (seg_end <= seg_start) return std::nullopt;
    double frac = (seg_end - seg_start) / (search.t2.jd() - search.t1.jd());
    int n_seg = std::max(MIN_COARSE_SAMPLES,
                         static_cast<int>(search.n_coarse * frac));
    return ApproachSearch{time::EpochTDB::from_jd(seg_start),
                          time::EpochTDB::from_jd(seg_end), search.max_sep,
                          n_seg, search.ast_diameter_km};
}

void append(Results& results, const std::optional<ClosestApproachResult>& one) {
    if (one) results.push_back(*one);
}

void sort_by_time(Results& results) {
    std::sort(
        results.begin(), results.end(),
        [](const ClosestApproachResult& a, const ClosestApproachResult& b) {
            return a.t_ca.jd() < b.t_ca.jd();
        });
}

// Results near segment boundaries may appear twice.
void remove_duplicates(Results& results) {
    results.erase(std::unique(results.begin(), results.end(),
                              [](const ClosestApproachResult& a,
                                 const ClosestApproachResult& b) {
                                  return std::abs(a.t_ca.jd() - b.t_ca.jd()) <
                                         DUPLICATE_WINDOW_JD;
                              }),
                  results.end());
}

/// Star direction [rad] at its catalogue epoch.
SkyAngles catalog_angles(const catalog::Star& star) {
    return {star.ra.to_rad(), star.dec.to_rad()};
}

/// Star direction [rad] at jd, with proper motion and parallax when
/// available.
SkyAngles angles_at(const catalog::Star& star, double jd) {
    if (!star.has_proper_motion()) return catalog_angles(star);
    auto coord = star.predict_at(time::EpochTDB::from_jd(jd));
    return {coord.ra().to_rad(), coord.dec().to_rad()};
}

/// Star direction [rad] at jd, moved as the context @p ctx asks.
template <typename Context>
SkyAngles star_angles(const Context& ctx, double jd) {
    return ctx.use_proper_motion ? angles_at(*ctx.star, jd)
                                 : catalog_angles(*ctx.star);
}

void check_window(const IChebyshevEphemeris& ephem,
                  const ApproachSearch& search) {
    if (search.t1.jd() >= search.t2.jd())
        throw std::invalid_argument(
            "ClosestApproachFinder::find: t1 must be < t2");
    if (search.t1.jd() < ephem.start_epoch().jd() ||
        search.t2.jd() > ephem.end_epoch().jd())
        throw std::out_of_range(
            "ClosestApproachFinder::find: time window outside ephemeris "
            "coverage");
}

/// Place [deg, AU] of the body of a segment, and its rates per day.
struct BodyMotion {
    double ra_deg, dec_deg, dist_au;
    double ra_rate_deg, dec_rate_deg;

    MovingDirection direction() const {
        return {{ra_deg * DEG_TO_RAD, dec_deg * DEG_TO_RAD},
                {ra_rate_deg * DEG_TO_RAD, dec_rate_deg * DEG_TO_RAD}};
    }
};

static BodyMotion motion_at(const catalog::ChebyshevSegment& segment,
                            double jd) {
    const auto [place, rate] = segment.evaluate_full(jd);
    return {std::get<0>(place), std::get<1>(place), std::get<2>(place),
            std::get<0>(rate), std::get<1>(rate)};
}

static void append(std::vector<ClosestApproachResult>& all,
                   const std::vector<ClosestApproachResult>& more) {
    all.insert(all.end(), more.begin(), more.end());
}

}  // namespace

std::pair<double, double> ClosestApproachFinder::separation_and_derivative(
    double jd, const EvalContext& ctx) {
    return separation_and_rate(motion_at(*ctx.segment, jd).direction(),
                               star_angles(ctx, jd));
}

// Root of d(theta)/dt in [ja, jb]; without a sign change, the end with the
// smaller separation.
double ClosestApproachFinder::brent_minimum(double ja, double jb,
                                            const EvalContext& ctx,
                                            double tol) {
    auto f = [&](double jd) {
        return separation_and_derivative(jd, ctx).second;
    };
    double fa = f(ja);
    double fb = f(jb);
    if (fa * fb > 0.0)
        return separation_and_derivative(ja, ctx).first <
                       separation_and_derivative(jb, ctx).first
                   ? ja
                   : jb;
    return brent_root(f, {ja, fa, jb, fb}, tol);
}

ClosestApproachResult ClosestApproachFinder::make_result(
    double jd, const EvalContext& ctx, std::optional<double> ast_diameter_km) {
    const BodyMotion body = motion_at(*ctx.segment, jd);
    const double theta = separation_and_derivative(jd, ctx).first;
    ClosestApproachResult r;
    r.t_ca = time::EpochTDB::from_jd(jd);
    r.separation = Angle::from_rad(theta);
    r.position_angle_deg = position_angle_deg(
        {body.ra_deg * DEG_TO_RAD, body.dec_deg * DEG_TO_RAD},
        star_angles(ctx, jd));
    r.relative_rate_arcsec_min =
        rate_arcsec_min(body.ra_rate_deg, body.dec_rate_deg, body.dec_deg);
    r.ast_apparent_diameter_arcsec =
        apparent_diameter_arcsec(ast_diameter_km, body.dist_au);
    r.is_occultation = (r.ast_apparent_diameter_arcsec > 0.0) &&
                       (theta * RAD_TO_DEG * ARCSEC_PER_DEG <
                        r.ast_apparent_diameter_arcsec / 2.0);
    return r;
}

// Coarse samples of the separation rate; every sign change from negative
// to positive is a minimum, refined by Brent.
std::vector<ClosestApproachResult> ClosestApproachFinder::find_in_segment(
    const catalog::ChebyshevSegment& segment, const catalog::Star& star,
    const ApproachSearch& search) {
    const EvalContext ctx{&segment, &star, true, true};
    const std::vector<Sample> samples =
        coarse_samples(search, [&](double jd) {
            return separation_and_derivative(jd, ctx);
        });
    Results results;
    for (std::size_t i = 0; i + 1 < samples.size(); ++i) {
        if (!brackets_minimum(samples[i], samples[i + 1], search.max_sep))
            continue;
        append(results,
               minimum_between(samples[i].jd, samples[i + 1].jd, ctx, search));
    }
    sort_by_time(results);
    return results;
}

std::optional<ClosestApproachResult> ClosestApproachFinder::minimum_between(
    double ja, double jb, const EvalContext& ctx,
    const ApproachSearch& search) {
    const double jd_min = brent_minimum(ja, jb, ctx);
    if (separation_and_derivative(jd_min, ctx).first > search.max_sep.to_rad())
        return std::nullopt;
    return make_result(jd_min, ctx, search.ast_diameter_km);
}

// The segments are contiguous: sweep t1..t2 segment by segment, with the
// coarse samples shared in proportion to each segment's length.
std::vector<ClosestApproachResult> ClosestApproachFinder::find(
    const IChebyshevEphemeris& ephem, const catalog::Star& star,
    const ApproachSearch& search) {
    check_window(ephem, search);
    Results all_results;
    for (double jd = search.t1.jd(); jd < search.t2.jd();) {
        const auto& seg =
            ephem.get_segment(time::EpochTDB::from_jd(jd + SEGMENT_PROBE_JD));
        jd = seg.t_end + SEGMENT_PROBE_JD;
        const auto part = search_in(seg, search);
        if (!part) continue;
        append(all_results, find_in_segment(seg, star, *part));
    }
    sort_by_time(all_results);
    remove_duplicates(all_results);
    return all_results;
}

}  // namespace astdyn::astrometry
