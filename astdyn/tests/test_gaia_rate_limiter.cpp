// The Gaia TAP rate limiter spaces queries but does not delay the first.
#include "../src/catalog/gaia/GaiaTapSession.hpp"

#include <gtest/gtest.h>

#include <chrono>

using ioc::gaia::TapRateLimiter;

namespace {

constexpr int kQueriesPerMinute = 600;  // 100 ms between queries
constexpr double kFirstQueryMaxMs = 20.0;
constexpr double kSecondQueryMinMs = 90.0;

double milliseconds_of(TapRateLimiter& limiter) {
    const auto start = std::chrono::steady_clock::now();
    limiter.wait_for_turn();
    return std::chrono::duration<double, std::milli>(
               std::chrono::steady_clock::now() - start)
        .count();
}

}  // namespace

TEST(GaiaRateLimiter, FirstQueryStartsAtOnceAndTheSecondWaits) {
    TapRateLimiter limiter(kQueriesPerMinute);
    EXPECT_LT(milliseconds_of(limiter), kFirstQueryMaxMs);
    EXPECT_GE(milliseconds_of(limiter), kSecondQueryMinMs);
}
