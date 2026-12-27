#include "GaiaTapSession.hpp"

#include "GaiaTapConstants.hpp"
#include "GaiaTapCsv.hpp"
#include "GaiaTapHttp.hpp"
#include "astdyn/io/FailedDownloads.hpp"

#include <thread>

namespace ioc::gaia {

TapRateLimiter::TapRateLimiter(int queries_per_minute)
    : queries_per_minute_(queries_per_minute) {}

void TapRateLimiter::wait_for_turn() {
    using std::chrono::milliseconds;
    // The first query has nobody to wait for.
    if (queries_per_minute_ <= 0 || !last_query_time_) {
        last_query_time_ = std::chrono::steady_clock::now();
        return;
    }
    auto elapsed_ms = std::chrono::duration_cast<milliseconds>(
                          std::chrono::steady_clock::now() - *last_query_time_)
                          .count();
    long min_interval_ms = tap::MILLISECONDS_PER_MINUTE / queries_per_minute_;
    if (elapsed_ms < min_interval_ms) {
        std::this_thread::sleep_for(milliseconds(min_interval_ms - elapsed_ms));
    }
    last_query_time_ = std::chrono::steady_clock::now();
}

void TapRateLimiter::set_rate(int queries_per_minute) {
    queries_per_minute_ = queries_per_minute;
}

GaiaTapSession::GaiaTapSession(GaiaRelease release)
    : release(release),
      rate_limiter(tap::DEFAULT_QUERIES_PER_MINUTE),
      timeout_seconds(tap::DEFAULT_TIMEOUT_SECONDS),
      max_retries(tap::DEFAULT_MAX_RETRIES),
      tap_url(tap::SYNC_URL) {}

std::vector<GaiaStar> GaiaTapSession::stars_of_query(
    const std::string& adql) {
    for (int retry = 0;; ++retry) {
        try {
            return stars_of_one_attempt(adql);
        } catch (const GaiaException& error) {
            bool should_retry = error.code() == ErrorCode::NETWORK_ERROR &&
                                retry < max_retries;
            if (!should_retry) {
                astdyn::io::note_failed_download(tap::SERVICE_NAME,
                                                 error.what());
                throw;
            }
        }
        std::this_thread::sleep_for(
            std::chrono::seconds(tap::RETRY_BACKOFF_SECONDS * (retry + 1)));
    }
}

std::vector<GaiaStar> GaiaTapSession::stars_of_one_attempt(
    const std::string& adql) {
    rate_limiter.wait_for_turn();
    std::string form = tap::QUERY_FORM_PREFIX + tap::url_encoded(adql);
    tap::HttpEndpoint endpoint{tap_url, timeout_seconds};
    const std::string answer = tap::post_form(endpoint, form);
    if (!tap::is_complete_csv(answer))
        throw GaiaException(ErrorCode::NETWORK_ERROR, "incomplete answer");
    return tap::stars_from_csv(answer);
}

}  // namespace ioc::gaia
