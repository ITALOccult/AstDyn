/**
 * @file ProcessWide.hpp
 * @brief The one place where the library keeps state for the whole process.
 */
#ifndef ASTDYN_CORE_PROCESS_WIDE_HPP
#define ASTDYN_CORE_PROCESS_WIDE_HPP

namespace astdyn::core {

/**
 * @brief The object of type @p State shared by the whole process, built at
 *        its first use.
 *
 * For the caches, the tables read once and the singletons that the public
 * API requires (Logger::getInstance(), set_offline_mode(),
 * load_leap_seconds()...). A class with a private constructor befriends it.
 * The state guards itself against concurrent use.
 */
template <typename State>
// uses-cert: ignore[AD-003] the public API has process-wide state; only here
State& process_wide() {
    static State state;
    return state;
}

}  // namespace astdyn::core

#endif  // ASTDYN_CORE_PROCESS_WIDE_HPP
