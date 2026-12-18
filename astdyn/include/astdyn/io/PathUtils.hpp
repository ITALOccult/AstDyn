/**
 * @file PathUtils.hpp
 * @brief Helpers for file paths written in configuration files.
 */

#ifndef ASTDYN_IO_PATHUTILS_HPP
#define ASTDYN_IO_PATHUTILS_HPP

#include <string>

namespace astdyn::io {

/**
 * @brief Path with a leading "~" replaced by the user's home directory.
 *
 * Configuration files and the manual write paths such as
 * "~/.ioccultcalc/ephemerides/de440s.bsp", but only a shell expands the tilde:
 * opened as they are, those paths name a directory called "~". Only "~" alone
 * and "~/" or "~\" at the start are expanded, from HOME or, when HOME is
 * unset (Windows), from USERPROFILE. Any other path, "~user/..." included, is
 * returned unchanged, and so is every path when neither variable is set.
 */
[[nodiscard]] std::string expand_home(const std::string& path);

/**
 * @brief The user's home directory: HOME, or USERPROFILE when HOME is unset or
 *        empty (a Windows program not started from an MSYS or Cygwin shell).
 * @return Empty when neither variable is set.
 */
[[nodiscard]] std::string home_directory();

/**
 * @brief Value of the environment variable @p name.
 * @throws std::runtime_error when the variable is unset or empty.
 */
[[nodiscard]] std::string required_environment(const char* name);

}  // namespace astdyn::io

#endif  // ASTDYN_IO_PATHUTILS_HPP
