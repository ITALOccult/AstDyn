/**
 * @file Switch.hpp
 * @brief The two positions of an option, readable at the call.
 */
#ifndef ASTDYN_CORE_SWITCH_HPP
#define ASTDYN_CORE_SWITCH_HPP

namespace astdyn::core {

/// Position of an option: set_verbose(Switch::On) says what
/// set_verbose(true) leaves to guess. From a bool: Switch{is_verbose}.
enum class Switch : bool { Off = false, On = true };

/// Whether @p position is On.
constexpr bool is_on(Switch position) noexcept {
    return position == Switch::On;
}

}  // namespace astdyn::core

#endif  // ASTDYN_CORE_SWITCH_HPP
