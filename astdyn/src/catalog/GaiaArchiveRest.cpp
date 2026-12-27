#include "GaiaArchiveRest.hpp"

#include "GaiaDR3CatalogConstants.hpp"
#include "astdyn/core/ProcessWide.hpp"

namespace astdyn::catalog::gaia_dr3 {

void GaiaArchiveRest::begin() {
    const std::lock_guard<std::mutex> lock(mutex_);
    failure_time_ = Clock::now();
}

void GaiaArchiveRest::end() {
    const std::lock_guard<std::mutex> lock(mutex_);
    failure_time_.reset();
}

bool GaiaArchiveRest::is_resting(Clock::time_point now) const {
    const std::lock_guard<std::mutex> lock(mutex_);
    return failure_time_ &&
           now - *failure_time_ < std::chrono::seconds(ARCHIVE_REST_SECONDS);
}

GaiaArchiveRest& archive_rest() {
    return core::process_wide<GaiaArchiveRest>();
}

}  // namespace astdyn::catalog::gaia_dr3
