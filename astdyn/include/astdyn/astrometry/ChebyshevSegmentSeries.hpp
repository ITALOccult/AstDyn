/**
 * @file ChebyshevSegmentSeries.hpp
 * @brief Ephemeris answered by a series of fitted Chebyshev segments.
 */
#ifndef ASTDYN_ASTROMETRY_CHEBYSHEV_SEGMENT_SERIES_HPP
#define ASTDYN_ASTROMETRY_CHEBYSHEV_SEGMENT_SERIES_HPP

#include "astdyn/astrometry/ChebyshevWindow.hpp"
#include "astdyn/astrometry/IChebyshevEphemeris.hpp"
#include <vector>

namespace astdyn::astrometry {

/// Segments over a window; the derived class fits them and says which one
/// covers an epoch (get_segment()).
class ChebyshevSegmentSeries : public IChebyshevEphemeris {
public:
    std::tuple<double, double, double> evaluate(
        time::EpochTDB epoch) const override {
        return get_segment(epoch).evaluate_all(epoch.jd());
    }

    std::pair<std::tuple<double, double, double>,
              std::tuple<double, double, double>>
    evaluate_full(time::EpochTDB epoch) const override {
        return get_segment(epoch).evaluate_full(epoch.jd());
    }

    time::EpochTDB start_epoch() const override { return start_epoch_; }
    time::EpochTDB end_epoch() const override { return end_epoch_; }
    size_t num_segments() const override { return segments_.size(); }

protected:
    /// Empty series over @p window.
    explicit ChebyshevSegmentSeries(const ChebyshevWindow& window)
        : start_epoch_(window.start),
          end_epoch_(window.end),
          jd_start_(window.start.jd()),
          jd_end_(window.end.jd()) {}

    std::vector<catalog::ChebyshevSegment> segments_;
    time::EpochTDB start_epoch_;
    time::EpochTDB end_epoch_;
    double jd_start_;
    double jd_end_;
};

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_CHEBYSHEV_SEGMENT_SERIES_HPP
