#!/bin/bash
# Compiles one measurement program of the manual against a built AstDyn.
#   build_bench.sh <program.cpp> <cmake build directory>
# The library must have been built in Release mode (libastdyn.a).
set -e
src=$1
build=$2
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../.." && pwd)
c++ -O3 -DNDEBUG -std=c++23 -march=native -ffp-contract=off -fopenmp \
    -I"$root/include" -I"$build/astdyn/include" -I"$root/examples/basic" \
    -isystem /usr/include/eigen3 "$src" -o "${src%.cpp}" \
    "$build/astdyn/src/libastdyn.a" -lboost_filesystem -lboost_program_options \
    -lboost_date_time -lcurl -lsqlite3 -lxml2 -lz -lgomp -lpthread
