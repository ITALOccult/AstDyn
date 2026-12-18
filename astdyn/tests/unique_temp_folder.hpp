#pragma once

#include <gtest/gtest.h>

#include <filesystem>
#include <string>

#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif

namespace astdyn::testing {

/// A temporary folder of the running test alone: with ctest -j the tests run
/// as separate processes at the same time, and a shared folder made one test
/// delete or overwrite the files of another.
inline std::filesystem::path unique_temp_folder(const std::string& prefix) {
#ifdef _WIN32
    const int process_id = _getpid();
#else
    const int process_id = static_cast<int>(::getpid());
#endif
    const auto* test = ::testing::UnitTest::GetInstance()->current_test_info();
    const std::string test_name = test != nullptr ? test->name() : "none";
    return std::filesystem::temp_directory_path() /
           (prefix + "_" + test_name + "_" + std::to_string(process_id));
}

}  // namespace astdyn::testing
