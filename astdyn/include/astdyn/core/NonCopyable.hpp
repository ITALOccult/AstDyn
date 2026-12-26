/**
 * @file NonCopyable.hpp
 * @brief Base of the classes that own a resource and must not be copied.
 */
#ifndef ASTDYN_CORE_NON_COPYABLE_HPP
#define ASTDYN_CORE_NON_COPYABLE_HPP

namespace astdyn::core {

/// Forbids copy and assignment of the classes derived from it.
class NonCopyable {
public:
    NonCopyable(const NonCopyable&) = delete;
    NonCopyable& operator=(const NonCopyable&) = delete;

protected:
    NonCopyable() = default;
    ~NonCopyable() = default;
};

}  // namespace astdyn::core

#endif  // ASTDYN_CORE_NON_COPYABLE_HPP
