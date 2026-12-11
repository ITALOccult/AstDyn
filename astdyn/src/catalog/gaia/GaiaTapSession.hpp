#pragma once
/// State and query loop behind GaiaClient.

#include <astdyn/catalog/gaia/types.h>

#include <chrono>
#include <optional>
#include <string>
#include <vector>

namespace ioc::gaia {

/// Spaces queries so that at most queries_per_minute start each minute.
class TapRateLimiter {
public:
    explicit TapRateLimiter(int queries_per_minute);

    /// Sleeps until the next query may start, then records its start.
    void wait_for_turn();

    /// 0 or less removes the limit.
    void set_rate(int queries_per_minute);

private:
    int queries_per_minute_;
    std::optional<std::chrono::steady_clock::time_point> last_query_time_;
};

/// One release of the Gaia archive with its query settings.
class GaiaTapSession {
public:
    explicit GaiaTapSession(GaiaRelease release);

    /// Stars of an ADQL query; network errors are retried with a growing
    /// pause, max_retries times.
    std::vector<GaiaStar> stars_of_query(const std::string& adql);

    GaiaRelease release;
    TapRateLimiter rate_limiter;
    int timeout_seconds;
    int max_retries;
    std::string tap_url;

private:
    std::vector<GaiaStar> stars_of_one_attempt(const std::string& adql);
};

}  // namespace ioc::gaia
