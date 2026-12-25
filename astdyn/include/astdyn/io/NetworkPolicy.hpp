/**
 * @file NetworkPolicy.hpp
 * @brief Process-wide switch that forbids every online access (offline mode).
 *
 * A caller that supplies all data locally (for example OccultWatcher Cloud,
 * which runs ioccultcalc with its own .eq1, star and asteroid files) must be
 * sure that nothing is silently fetched from the network: an AstDyS
 * prediction that quietly fell back to a Horizons orbit would look like a
 * valid result. In offline mode every network client calls
 * require_network_access() before opening a connection, and the call throws.
 */

#ifndef ASTDYN_IO_NETWORKPOLICY_HPP
#define ASTDYN_IO_NETWORKPOLICY_HPP

#include <stdexcept>
#include <string>
#include "astdyn/core/Switch.hpp"

namespace astdyn::io {

/// Thrown when a network access is attempted while offline mode is on.
/// Network clients that normally turn failures into "no data" must let this
/// one through: it means the caller's data set is incomplete, not that a
/// server was unreachable.
class OfflineModeError : public std::runtime_error {
public:
    explicit OfflineModeError(const std::string& service);
};

/// Turns offline mode on or off for the whole process.
void set_offline_mode(core::Switch mode);
/// As above, from a bool.
[[deprecated(
    "use set_offline_mode(core::Switch); will be removed by "
    "2027-03-01")]]
void set_offline_mode(bool is_offline);

[[nodiscard]] bool is_offline_mode() noexcept;

/// Throws OfflineModeError naming @p service when offline mode is on.
void require_network_access(const std::string& service);

}  // namespace astdyn::io

#endif  // ASTDYN_IO_NETWORKPOLICY_HPP
