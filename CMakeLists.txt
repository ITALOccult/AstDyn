cmake_minimum_required(VERSION 3.15)

# The library, its tools, tests, examples and validation are defined in astdyn/CMakeLists.txt.
# This file only lets the build start from the repository root:
#   cmake -S . -B build && cmake --build build && ctest --test-dir build
project(AstDynRepository LANGUAGES CXX)

enable_testing()
add_subdirectory(astdyn)
