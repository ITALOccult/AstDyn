/**
 * @file FailedDownloads.cpp
 * @brief The record of the failed downloads, shared by all the clients.
 */
#include "astdyn/io/FailedDownloads.hpp"

#include <iostream>
#include <mutex>
#include <set>

#include "astdyn/core/ProcessWide.hpp"

namespace astdyn::io {
namespace {

struct FailureRecord {
    std::mutex mutex;
    std::size_t count = 0;
    std::set<std::string> messages;
};

}  // namespace

void note_failed_download(const std::string& service,
                          const std::string& reason) {
    auto& record = core::process_wide<FailureRecord>();
    const std::string message = service + ": " + reason;
    const std::lock_guard<std::mutex> lock(record.mutex);
    ++record.count;
    if (record.messages.insert(message).second)
        std::cerr << "[rete] ERRORE: scaricamento non riuscito da " << message
                  << "\n";
}

std::size_t failed_download_count() {
    auto& record = core::process_wide<FailureRecord>();
    const std::lock_guard<std::mutex> lock(record.mutex);
    return record.count;
}

}  // namespace astdyn::io
