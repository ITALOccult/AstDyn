#pragma once

#include <cstdlib>
#include <fstream>
#include <string>

namespace astdyn::testing {

/// Absolute path of a fixture in tests/data, or an empty string when it is missing.
/// ctest runs from the build directory, so a path relative to the source tree is not enough:
/// the CMake definition ASTDYN_TEST_DATA_DIR is tried first, then ASTDYN_TEST_DATA.
inline std::string test_data_file(const std::string& name) {
#ifdef ASTDYN_TEST_DATA_DIR
    if (const std::string path = std::string(ASTDYN_TEST_DATA_DIR) + "/" + name; std::ifstream(path).good()) return path;
#endif
    if (const char* directory = std::getenv("ASTDYN_TEST_DATA")) {
        if (const std::string path = std::string(directory) + "/" + name; std::ifstream(path).good()) return path;
    }
    for (const char* directory : {"tests/data/", "../tests/data/", "../../tests/data/"}) {
        if (const std::string path = std::string(directory) + name; std::ifstream(path).good()) return path;
    }
    return {};
}

}  // namespace astdyn::testing
