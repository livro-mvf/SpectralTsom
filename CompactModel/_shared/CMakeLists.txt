# CompactModel shared numerical tools.
#
# Stand-alone build (does not touch the legacy project build):
#
#   cmake -S CompactModel/_shared -B CompactModel/_build -DCMAKE_BUILD_TYPE=Release
#   cmake --build CompactModel/_build -j
#
# Produces CompactModel/_build/bin/tsomc_run, linked against the bgclib
# TSOMCompact model (bgclib/Models/TSOMCompact). Flags are fixed and recorded in
# every manifest: no fast-math and no -march=native, for reproducibility.

cmake_minimum_required(VERSION 3.25)
project(CompactModelTools VERSION 1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

find_package(MPI REQUIRED)
find_package(PkgConfig REQUIRED)
pkg_check_modules(PETSC REQUIRED IMPORTED_TARGET PETSc)
find_package(yaml-cpp REQUIRED)

# Targets expected by bgclib/CMakeLists.txt.
add_library(anomalous_project_options INTERFACE)
target_compile_features(anomalous_project_options INTERFACE cxx_std_23)
target_compile_options(anomalous_project_options INTERFACE $<$<CONFIG:Release>:-O3>)
add_library(anomalous_project_warnings INTERFACE)
target_compile_options(anomalous_project_warnings INTERFACE -Wall -Wextra -Wpedantic -Wshadow)

get_filename_component(REPO_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)
add_subdirectory("${REPO_ROOT}/bgclib" "${CMAKE_BINARY_DIR}/bgclib")

add_executable(tsomc_run src/tsomc_run.cpp)
target_link_libraries(tsomc_run PRIVATE bgclib yaml-cpp::yaml-cpp MPI::MPI_CXX PkgConfig::PETSC
                                        anomalous_project_options anomalous_project_warnings)
target_compile_definitions(tsomc_run PRIVATE
    TSOMC_CXX_FLAGS="${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_RELEASE} -O3"
    TSOMC_COMPILER="${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}"
    TSOMC_PETSC_VERSION="${PETSC_VERSION}")
