#include "astdyn/io/NetworkPolicy.hpp"

#include <atomic>

namespace astdyn::io {

namespace {
std::atomic<bool> g_is_offline{false};
}

OfflineModeError::OfflineModeError(const std::string& service)
    : std::runtime_error("off-line mode: access to " + service +
                         " refused (all data must be supplied locally)") {}

void set_offline_mode(bool is_offline) {
    g_is_offline.store(is_offline, std::memory_order_release);
}

bool is_offline_mode() noexcept {
    return g_is_offline.load(std::memory_order_acquire);
}

void require_network_access(const std::string& service) {
    if (is_offline_mode()) throw OfflineModeError(service);
}

}  // namespace astdyn::io
