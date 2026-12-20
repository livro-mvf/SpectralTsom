# Fractional mobile-immobile model (Mittag-Leffler retention): verification phases.
#
# Built from the root project, but without anomalous_project_options: C++20, and neither
# -march=native nor -ffast-math, because round-off-level results are reported.

find_package(yaml-cpp REQUIRED)

# The commit is read at every build, not at configure time (see cmake/git_commit.cmake).
set(FRAC_GENERATED_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated")
add_custom_target(frac_git_commit
    COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
            -DOUT=${FRAC_GENERATED_DIR}/frac_git_commit.hpp
            -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/git_commit.cmake
    BYPRODUCTS ${FRAC_GENERATED_DIR}/frac_git_commit.hpp
    COMMENT "Reading the git commit"
)

set(FRAC_OPT_FLAGS -O3)
string(TOUPPER "${CMAKE_BUILD_TYPE}" frac_build_type)
set(FRAC_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${frac_build_type}} ${FRAC_OPT_FLAGS}")

set(FRAC_RESULTS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/results" CACHE PATH "Output folder of the fractional phases")

function(frac_program name source)
    add_executable(${name} ${source})
    target_include_directories(${name} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include" "${FRAC_GENERATED_DIR}")
    add_dependencies(${name} frac_git_commit)
    target_link_libraries(${name} PRIVATE yaml-cpp)
    target_compile_options(${name} PRIVATE ${FRAC_OPT_FLAGS} -Wall -Wextra -Wpedantic -Wshadow)
    target_compile_definitions(${name} PRIVATE
        FRAC_CXX_FLAGS="${FRAC_CXX_FLAGS}"
    )
    set_target_properties(${name} PROPERTIES
        CXX_STANDARD 20
        CXX_STANDARD_REQUIRED ON
        CXX_EXTENSIONS OFF
        INTERPROCEDURAL_OPTIMIZATION OFF
    )
endfunction()

frac_program(frac_phase_a src/phase_a.cpp)

add_test(NAME fractional_phase_a
    COMMAND frac_phase_a "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseA/config.yaml" "${FRAC_RESULTS_DIR}/phaseA")
set_tests_properties(fractional_phase_a PROPERTIES FIXTURES_SETUP fractional_phase_a_ok)

frac_program(frac_phase_b src/phase_b.cpp)

add_test(NAME fractional_phase_b
    COMMAND frac_phase_b "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseB/config.yaml" "${FRAC_RESULTS_DIR}/phaseB")
set_tests_properties(fractional_phase_b PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok)

frac_program(frac_phase_c src/phase_c.cpp)

add_test(NAME fractional_phase_c
    COMMAND frac_phase_c "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseC/config.yaml" "${FRAC_RESULTS_DIR}/phaseC")
set_tests_properties(fractional_phase_c PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok)

# Phase D: tsom_run of github.com/livro-mvf/tsom at commit a74b50d (v1.0.0 solver), cloned and built
# unmodified inside the build tree, outside the versioned folders.
include(ExternalProject)
set(FRAC_TSOM_COMMIT a74b50d172eef97c37b2e0757d0d7cdd9c83c680)
ExternalProject_Add(tsom_v1
    GIT_REPOSITORY https://github.com/livro-mvf/tsom.git
    GIT_TAG ${FRAC_TSOM_COMMIT}
    GIT_SHALLOW OFF
    UPDATE_COMMAND ""
    SOURCE_SUBDIR src
    CMAKE_ARGS -DCMAKE_BUILD_TYPE=Release
    INSTALL_COMMAND ""
    BUILD_BYPRODUCTS <BINARY_DIR>/tsom_run
)
ExternalProject_Get_Property(tsom_v1 BINARY_DIR)
set(FRAC_TSOM_RUN "${BINARY_DIR}/tsom_run")

frac_program(frac_phase_d src/phase_d.cpp)
add_dependencies(frac_phase_d tsom_v1)
target_compile_definitions(frac_phase_d PRIVATE
    FRAC_TSOM_RUN="${FRAC_TSOM_RUN}"
    FRAC_TSOM_COMMIT="${FRAC_TSOM_COMMIT}"
)

add_test(NAME fractional_phase_d
    COMMAND frac_phase_d "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseD/config.yaml" "${FRAC_RESULTS_DIR}/phaseD")
set_tests_properties(fractional_phase_d PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok)

frac_program(frac_phase_e src/phase_e.cpp)

add_test(NAME fractional_phase_e
    COMMAND frac_phase_e "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseE/config.yaml" "${FRAC_RESULTS_DIR}/phaseE")
set_tests_properties(fractional_phase_e PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok)

# Phase F needs NLopt (SLSQP).
find_package(NLopt CONFIG REQUIRED)
frac_program(frac_phase_f src/phase_f.cpp)
if(TARGET NLopt::nlopt_cxx)          # Debian/Ubuntu package with the C++ interface
    set(FRAC_NLOPT_TARGET NLopt::nlopt_cxx)
else()
    set(FRAC_NLOPT_TARGET NLopt::nlopt)
endif()
target_link_libraries(frac_phase_f PRIVATE ${FRAC_NLOPT_TARGET})

add_test(NAME fractional_phase_f
    COMMAND frac_phase_f "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseF/config.yaml" "${FRAC_RESULTS_DIR}/phaseF")
set_tests_properties(fractional_phase_f PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok TIMEOUT 14400)

frac_program(frac_phase_f4 src/phase_f4.cpp)
target_link_libraries(frac_phase_f4 PRIVATE ${FRAC_NLOPT_TARGET})
add_test(NAME fractional_phase_f4
    COMMAND frac_phase_f4 "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseF4/config.yaml" "${FRAC_RESULTS_DIR}/phaseF4")
set_tests_properties(fractional_phase_f4 PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok)

frac_program(frac_phase_g src/phase_g.cpp)
add_test(NAME fractional_phase_g
    COMMAND frac_phase_g "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseG/config.yaml" "${FRAC_RESULTS_DIR}/phaseG")
set_tests_properties(fractional_phase_g PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok TIMEOUT 14400)

# Phase F5: figure data; uses tsom_run as Phase D.
frac_program(frac_phase_f5 src/phase_f5.cpp)
add_dependencies(frac_phase_f5 tsom_v1)
target_compile_definitions(frac_phase_f5 PRIVATE
    FRAC_TSOM_RUN="${FRAC_TSOM_RUN}"
    FRAC_TSOM_COMMIT="${FRAC_TSOM_COMMIT}")
add_test(NAME fractional_phase_f5
    COMMAND frac_phase_f5 "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseF5/config.yaml" "${FRAC_RESULTS_DIR}/phaseF5")
set_tests_properties(fractional_phase_f5 PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok TIMEOUT 3600)

frac_program(frac_phase_h src/phase_h.cpp)
add_test(NAME fractional_phase_h
    COMMAND frac_phase_h "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseH/config.yaml" "${FRAC_RESULTS_DIR}/phaseH")
set_tests_properties(fractional_phase_h PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok TIMEOUT 36000)

frac_program(frac_phase_h_refine src/phase_h_refine.cpp)
add_test(NAME fractional_phase_h_refine
    COMMAND frac_phase_h_refine "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseH_refine/config.yaml" "${FRAC_RESULTS_DIR}/phaseH_refine")
set_tests_properties(fractional_phase_h_refine PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok TIMEOUT 36000)

frac_program(frac_phase_j src/phase_j.cpp)
add_test(NAME fractional_phase_j
    COMMAND frac_phase_j "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseJ/config.yaml" "${FRAC_RESULTS_DIR}/phaseJ")
set_tests_properties(fractional_phase_j PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok TIMEOUT 3600)

# Phase I needs GRIPP (gripp-inverseproblem/Gripp at a fixed commit), from a local clone that is
# not modified: the configuration stops if its HEAD differs or a tracked file was changed.
set(FRAC_GRIPP_COMMIT 63506f641f20bccb8b053e129e50c76ab2a5c6cd)
set(FRAC_GRIPP_SOURCE_DIR "${CMAKE_SOURCE_DIR}/../Gripp" CACHE PATH "Local clone of GRIPP")
execute_process(COMMAND git rev-parse HEAD WORKING_DIRECTORY "${FRAC_GRIPP_SOURCE_DIR}"
                OUTPUT_VARIABLE frac_gripp_head OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE frac_gripp_git)
execute_process(COMMAND git diff-index --quiet HEAD -- WORKING_DIRECTORY "${FRAC_GRIPP_SOURCE_DIR}"
                RESULT_VARIABLE frac_gripp_dirty)
if(NOT frac_gripp_git EQUAL 0 OR NOT frac_gripp_head STREQUAL FRAC_GRIPP_COMMIT OR NOT frac_gripp_dirty EQUAL 0)
    message(FATAL_ERROR "GRIPP at ${FRAC_GRIPP_SOURCE_DIR} must be the unmodified commit ${FRAC_GRIPP_COMMIT} (found '${frac_gripp_head}')")
endif()
set(GRIPP_ENABLE_PETSC OFF CACHE BOOL "" FORCE)
set(GRIPP_ENABLE_ADOLC OFF CACHE BOOL "" FORCE)
set(GRIPP_ENABLE_NATIVE_ARCH OFF CACHE BOOL "" FORCE)
set(GRIPP_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(GRIPP_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(GRIPP_BUILD_PAPER OFF CACHE BOOL "" FORCE)
add_subdirectory("${FRAC_GRIPP_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/gripp" EXCLUDE_FROM_ALL)

frac_program(frac_phase_i src/phase_i.cpp)
target_link_libraries(frac_phase_i PRIVATE GRIPP::core)
target_compile_definitions(frac_phase_i PRIVATE FRAC_GRIPP_COMMIT="${FRAC_GRIPP_COMMIT}")
add_test(NAME fractional_phase_i
    COMMAND frac_phase_i "${CMAKE_CURRENT_SOURCE_DIR}/cases/phaseI/config.yaml" "${FRAC_RESULTS_DIR}/phaseI")
set_tests_properties(fractional_phase_i PROPERTIES FIXTURES_REQUIRED fractional_phase_a_ok TIMEOUT 86400)
