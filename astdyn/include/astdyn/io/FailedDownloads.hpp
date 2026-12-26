#pragma once
/**
 * @file FailedDownloads.hpp
 * @brief Downloads that failed since the process started.
 *
 * The network clients turn a failure into "no data", and the computation
 * goes on without them. Every client notes the failure here too, so that a
 * program can tell a complete result from one that lacks data.
 */

#include <cstddef>
#include <string>

namespace astdyn::io {

/// Records a download from @p service that failed for good, retries
/// included. Each different failure is written once to the standard error.
void note_failed_download(const std::string& service,
                          const std::string& reason);

/// How many downloads failed since the process started.
[[nodiscard]] std::size_t failed_download_count();

}  // namespace astdyn::io
