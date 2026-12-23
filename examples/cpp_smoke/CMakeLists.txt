cmake_minimum_required(VERSION 3.16)
project(simcore_cpp_smoke LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../.." simcore_build)

find_package(Threads REQUIRED)

add_executable(cpp_smoke main.cpp)
target_link_libraries(cpp_smoke PRIVATE simcore::ffi Threads::Threads)
