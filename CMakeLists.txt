# SPDX-License-Identifier: MIT OR Apache-2.0
#
# Builds simcore-ffi with Cargo and exports the imported target simcore::ffi.
# Works as a top-level project, via add_subdirectory, and via FetchContent.

cmake_minimum_required(VERSION 3.16)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    project(simcore VERSION 0.4.0 LANGUAGES C CXX)
else()
    project(simcore VERSION 0.4.0 LANGUAGES C CXX)
endif()

set(SIMCORE_CARGO_PROFILE "release" CACHE STRING "Cargo profile used to build simcore-ffi (release or dev)")
set_property(CACHE SIMCORE_CARGO_PROFILE PROPERTY STRINGS release dev)

find_program(SIMCORE_CARGO_EXECUTABLE NAMES cargo cargo.exe)
if(NOT SIMCORE_CARGO_EXECUTABLE)
    message(FATAL_ERROR "cargo is required to build simcore::ffi")
endif()

set(SIMCORE_CARGO_TARGET_DIR "${CMAKE_CURRENT_BINARY_DIR}/cargo")
if(SIMCORE_CARGO_PROFILE STREQUAL "dev")
    set(_simcore_profile_dir "debug")
    set(_simcore_cargo_profile_args --profile dev)
else()
    set(_simcore_profile_dir "release")
    set(_simcore_cargo_profile_args --release)
endif()

if(WIN32)
    set(SIMCORE_FFI_LIB "${SIMCORE_CARGO_TARGET_DIR}/${_simcore_profile_dir}/simcore_ffi.lib")
else()
    set(SIMCORE_FFI_LIB "${SIMCORE_CARGO_TARGET_DIR}/${_simcore_profile_dir}/libsimcore_ffi.a")
endif()

add_custom_command(
    OUTPUT "${SIMCORE_FFI_LIB}"
    COMMAND "${SIMCORE_CARGO_EXECUTABLE}" build ${_simcore_cargo_profile_args}
            -p simcore-ffi --target-dir "${SIMCORE_CARGO_TARGET_DIR}"
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    DEPENDS
        "${CMAKE_CURRENT_SOURCE_DIR}/Cargo.toml"
        "${CMAKE_CURRENT_SOURCE_DIR}/Cargo.lock"
        "${CMAKE_CURRENT_SOURCE_DIR}/crates/simcore-ffi/src/lib.rs"
        "${CMAKE_CURRENT_SOURCE_DIR}/crates/simcore/src/lib.rs"
        "${CMAKE_CURRENT_SOURCE_DIR}/crates/simcore/src/collision.rs"
        "${CMAKE_CURRENT_SOURCE_DIR}/crates/simcore/src/assembly.rs"
        "${CMAKE_CURRENT_SOURCE_DIR}/crates/simcore/src/study.rs"
        "${CMAKE_CURRENT_SOURCE_DIR}/crates/simcore/src/kinematics.rs"
    COMMENT "Building simcore-ffi (${SIMCORE_CARGO_PROFILE})"
    VERBATIM
)

add_custom_target(simcore_ffi_cargo DEPENDS "${SIMCORE_FFI_LIB}")

add_library(simcore_ffi INTERFACE)
add_library(simcore::ffi ALIAS simcore_ffi)
add_dependencies(simcore_ffi simcore_ffi_cargo)
target_include_directories(simcore_ffi INTERFACE
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
    "$<INSTALL_INTERFACE:include>"
)

if(WIN32)
    target_link_libraries(simcore_ffi INTERFACE
        "${SIMCORE_FFI_LIB}"
        ws2_32 userenv bcrypt ntdll advapi32
    )
elseif(APPLE)
    target_link_libraries(simcore_ffi INTERFACE
        "-force_load" "${SIMCORE_FFI_LIB}"
    )
    find_library(SIMCORE_SECURITY_FRAMEWORK Security)
    find_library(SIMCORE_SYSTEM_FRAMEWORK System)
    if(SIMCORE_SECURITY_FRAMEWORK)
        target_link_libraries(simcore_ffi INTERFACE "${SIMCORE_SECURITY_FRAMEWORK}")
    endif()
    if(SIMCORE_SYSTEM_FRAMEWORK)
        target_link_libraries(simcore_ffi INTERFACE "${SIMCORE_SYSTEM_FRAMEWORK}")
    endif()
else()
    target_link_libraries(simcore_ffi INTERFACE
        "-Wl,--whole-archive"
        "${SIMCORE_FFI_LIB}"
        "-Wl,--no-whole-archive"
        pthread dl m
    )
endif()
