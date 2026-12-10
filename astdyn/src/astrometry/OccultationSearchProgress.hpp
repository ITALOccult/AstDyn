#ifndef ASTDYN_SRC_ASTROMETRY_OCCULTATION_SEARCH_PROGRESS_HPP
#define ASTDYN_SRC_ASTROMETRY_OCCULTATION_SEARCH_PROGRESS_HPP

/**
 * @file OccultationSearchProgress.hpp
 * @brief Thread-safe progress and cancellation of a segment search
 *        (internal to OccultationLogic).
 */

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <functional>

namespace astdyn::astrometry::occultation {

/// Reports the share of segments done to an optional callback; the callback
/// cancels the search by returning false.
class SearchProgress {
public:
    SearchProgress(const std::function<bool(double)>& callback,
                   std::size_t segments)
        : callback_(callback), total_(static_cast<double>(segments)) {}

    /// True once the callback asked to stop.
    [[nodiscard]] bool is_cancelled() const {
        return is_cancelled_.load(std::memory_order_relaxed);
    }

    /// One more segment done.
    void count_segment() {
        if (!callback_ || !(total_ > 0)) return;
        const int done = done_.fetch_add(1, std::memory_order_relaxed) + 1;
        if (!callback_(std::min(1.0, static_cast<double>(done) / total_)))
            is_cancelled_.store(true, std::memory_order_relaxed);
    }

private:
    const std::function<bool(double)>& callback_;
    double total_;
    std::atomic<int> done_{0};
    std::atomic<bool> is_cancelled_{false};
};

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_SEARCH_PROGRESS_HPP
