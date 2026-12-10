/**
 * @file DailySegmentSpans.hpp
 * @brief Division of an interval into the daily Chebyshev segments.
 */
#ifndef ASTDYN_ASTROMETRY_DAILY_SEGMENT_SPANS_HPP
#define ASTDYN_ASTROMETRY_DAILY_SEGMENT_SPANS_HPP

#include <algorithm>
#include <vector>

namespace astdyn::astrometry {

/// Centre and length of one Chebyshev segment.
struct SegmentSpan {
    double center_jd = 0.0;
    double duration_days = 0.0;
};

/// One-day spans from @p jd_start; the last one ends at @p jd_end.
inline std::vector<SegmentSpan> daily_segment_spans(double jd_start,
                                                    double jd_end) {
    std::vector<SegmentSpan> spans;
    double current_jd = jd_start;
    while (current_jd < jd_end) {
        const double next_jd = std::min(current_jd + 1.0, jd_end);
        const double duration_days = next_jd - current_jd;
        spans.push_back({current_jd + duration_days / 2.0, duration_days});
        current_jd = next_jd;
    }
    return spans;
}

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_DAILY_SEGMENT_SPANS_HPP
