cmake_minimum_required(VERSION 3.16)
project(simcore_cpp_smoke LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT SIMCORE_LIB)
    message(FATAL_ERROR "Set SIMCORE_LIB to libsimcore_ffi.a (or the Windows .lib)")
endif()
if(NOT SIMCORE_INCLUDE)
    message(FATAL_ERROR "Set SIMCORE_INCLUDE to the directory that contains simcore.h")
endif()

add_executable(cpp_smoke main.cpp)
target_include_directories(cpp_smoke PRIVATE "${SIMCORE_INCLUDE}")

if(UNIX AND NOT APPLE)
    target_link_libraries(cpp_smoke PRIVATE
        "-Wl,--whole-archive" "${SIMCORE_LIB}" "-Wl,--no-whole-archive"
        dl pthread m)
elseif(APPLE)
    target_link_libraries(cpp_smoke PRIVATE "-force_load" "${SIMCORE_LIB}")
else()
    target_link_libraries(cpp_smoke PRIVATE "${SIMCORE_LIB}")
endif()
