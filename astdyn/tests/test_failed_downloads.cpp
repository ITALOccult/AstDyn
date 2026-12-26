/**
 * @file test_failed_downloads.cpp
 * @brief A failed download is counted, and its reason written once.
 */

#include <gtest/gtest.h>

#include <astdyn/io/FailedDownloads.hpp>
#include <astdyn/io/MPCClient.hpp>

#include <string>

using namespace astdyn;

TEST(FailedDownloads, EveryFailureCountsAndIsWrittenOnce) {
    const std::size_t before = io::failed_download_count();
    testing::internal::CaptureStderr();
    io::note_failed_download("a service", "HTTP 503");
    io::note_failed_download("a service", "HTTP 503");
    const std::string written = testing::internal::GetCapturedStderr();
    EXPECT_EQ(io::failed_download_count(), before + 2);
    const auto first = written.find("a service: HTTP 503");
    ASSERT_NE(first, std::string::npos);
    EXPECT_EQ(written.find("a service: HTTP 503", first + 1),
              std::string::npos);
}

TEST(FailedDownloads, AnUnreachableServerIsNoted) {
    io::MPCServices nowhere;
    nowhere.observatories_url = "file:///nowhere/ObsCodes.json";
    const std::size_t before = io::failed_download_count();
    const auto count =
        io::MPCClient(nowhere).update_observatories("unused.txt");
    ASSERT_FALSE(count.has_value());
    EXPECT_EQ(count.error(), io::MPCError::NetworkError);
    EXPECT_EQ(io::failed_download_count(), before + 1);
}
