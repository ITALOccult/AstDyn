/**
 * @file AsteroidChebyshevEphemeris.cpp
 * @brief Implementation of AsteroidChebyshevEphemeris.
 */

#include "astdyn/astrometry/AsteroidChebyshevEphemeris.hpp"
#include "astdyn/catalog/CatalogIntegration.hpp"
#include "astdyn/AstDynEngine.hpp"
#include "astdyn/astrometry/DailySegmentSpans.hpp"
#include <cmath>
#include <stdexcept>
#include <algorithm>

namespace astdyn::astrometry {

AsteroidChebyshevEphemeris::AsteroidChebyshevEphemeris(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial_elements,
    const ChebyshevWindow& window, const astdyn::AstDynConfig& config)
    : start_epoch_(window.start), end_epoch_(window.end) {
    jd_start_ = window.start.jd();
    jd_end_ = window.end.jd();

    if (jd_end_ <= jd_start_) {
        throw std::invalid_argument(
            "AsteroidChebyshevEphemeris: end_time must be after start_time.");
    }

    // One-day segments from jd_start_ (not aligned to midnight or noon).
    for (const SegmentSpan& span : daily_segment_spans(jd_start_, jd_end_))
        segments_.push_back(
            catalog::fit_chebyshev(initial_elements,
                                   {time::EpochTDB::from_jd(span.center_jd),
                                    span.duration_days, window.degree},
                                   config));
}

std::tuple<double, double, double> AsteroidChebyshevEphemeris::evaluate(
    time::EpochTDB epoch) const {
    double jd = epoch.jd();

    if (jd < jd_start_ || jd > jd_end_) {
        throw std::out_of_range(
            "AsteroidChebyshevEphemeris: requested epoch is outside the "
            "calculated interval.");
    }

    // Find the correct segment
    // Since segments are 1 day long starting from jd_start_:
    size_t index = static_cast<size_t>(std::floor(jd - jd_start_));
    if (index >= segments_.size()) {
        index = segments_.size() - 1;  // Safeguard for jd == jd_end_
    }

    return segments_[index].evaluate_all(jd);
}

std::pair<std::tuple<double, double, double>,
          std::tuple<double, double, double>>
AsteroidChebyshevEphemeris::evaluate_full(time::EpochTDB epoch) const {
    double jd = epoch.jd();

    if (jd < jd_start_ || jd > jd_end_) {
        throw std::out_of_range(
            "AsteroidChebyshevEphemeris: requested epoch is outside the "
            "calculated interval.");
    }

    size_t index = static_cast<size_t>(std::floor(jd - jd_start_));
    if (index >= segments_.size()) {
        index = segments_.size() - 1;
    }

    return segments_[index].evaluate_full(jd);
}

const catalog::ChebyshevSegment& AsteroidChebyshevEphemeris::get_segment(
    time::EpochTDB epoch) const {
    double jd = epoch.jd();
    if (jd < jd_start_ || jd > jd_end_) {
        throw std::out_of_range(
            "AsteroidChebyshevEphemeris: requested epoch out of range");
    }
    size_t index = static_cast<size_t>(std::floor(jd - jd_start_));
    if (index >= segments_.size()) index = segments_.size() - 1;
    return segments_[index];
}

}  // namespace astdyn::astrometry
