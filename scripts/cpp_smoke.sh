#!/usr/bin/env bash
# Build libsimcore_ffi.a and run the C++20 smoke test.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"
cargo build -p simcore-ffi
# Prefer g++ when /usr/bin/c++ is a clang that cannot see libstdc++.
cxx=${CXX:-}
if [[ -z "$cxx" && -x /usr/bin/g++ ]]; then
    cxx=/usr/bin/g++
fi
cmake_args=(-S examples/cpp_smoke -B examples/cpp_smoke/build
    -DSIMCORE_LIB="$root/target/debug/libsimcore_ffi.a"
    -DSIMCORE_INCLUDE="$root/include")
if [[ -n "$cxx" ]]; then
    cmake_args+=(-DCMAKE_CXX_COMPILER="$cxx")
fi
cmake "${cmake_args[@]}"
cmake --build examples/cpp_smoke/build
./examples/cpp_smoke/build/cpp_smoke
