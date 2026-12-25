#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/core/ProcessWide.hpp"

#include <atomic>

namespace astdyn::io {

namespace {
struct OfflineMode {
    std::atomic<bool> is_on{false};
};
}  // namespace

OfflineModeError::OfflineModeError(const std::string& service)
    : std::runtime_error("off-line mode: access to " + service +
                         " refused (all data must be supplied locally)") {}

void set_offline_mode(core::Switch mode) {
    core::process_wide<OfflineMode>().is_on.store(core::is_on(mode),
                                                  std::memory_order_release);
}

// uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
void set_offline_mode(bool is_offline) {
    set_offline_mode(core::Switch{is_offline});
}

bool is_offline_mode() noexcept {
    return core::process_wide<OfflineMode>().is_on.load(
        std::memory_order_acquire);
}

void require_network_access(const std::string& service) {
    if (is_offline_mode()) throw OfflineModeError(service);
}

}  // namespace astdyn::io
