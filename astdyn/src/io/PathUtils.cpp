#include "astdyn/io/PathUtils.hpp"

#include <cstdlib>
#include <stdexcept>

namespace astdyn::io {

namespace {

bool starts_with_home_tilde(const std::string& path) {
    if (path == "~") return true;
    const bool has_separator_after_tilde =
        path.size() >= 2 && (path[1] == '/' || path[1] == '\\');
    return path.front() == '~' && has_separator_after_tilde;
}

}  // namespace

/// HOME first: it is what a shell would use, also under MSYS or Cygwin on
/// Windows.
std::string home_directory() {
    for (const char* name : {"HOME", "USERPROFILE"}) {
        const char* value = std::getenv(name);
        if (value != nullptr && *value != '\0') return value;
    }
    return {};
}

std::string expand_home(const std::string& path) {
    if (path.empty() || !starts_with_home_tilde(path)) return path;
    const std::string home = home_directory();
    if (home.empty()) return path;
    return home + path.substr(1);
}

std::string required_environment(const char* name) {
    const char* value = std::getenv(name);
    if (value == nullptr || *value == '\0')
        throw std::runtime_error(std::string(name) + " is not set");
    return value;
}

}  // namespace astdyn::io
