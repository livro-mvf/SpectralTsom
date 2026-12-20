# Run at every build (cmake -P): writes OUT with the current commit, plus "-dirty" when tracked
# files differ from HEAD. The file is rewritten only when its content changes.
#   cmake -DSOURCE_DIR=<dir> -DOUT=<header> -P git_commit.cmake
execute_process(
    COMMAND git rev-parse HEAD
    WORKING_DIRECTORY "${SOURCE_DIR}"
    OUTPUT_VARIABLE commit
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
    RESULT_VARIABLE result
)
if(NOT result EQUAL 0)
    set(commit "unknown")
else()
    execute_process(COMMAND git update-index -q --refresh WORKING_DIRECTORY "${SOURCE_DIR}" OUTPUT_QUIET ERROR_QUIET)
    execute_process(COMMAND git diff-index --quiet HEAD -- WORKING_DIRECTORY "${SOURCE_DIR}" RESULT_VARIABLE dirty)
    if(NOT dirty EQUAL 0)
        string(APPEND commit "-dirty")
    endif()
endif()

set(content "// Generated at build time by fractional/cmake/git_commit.cmake.\n#pragma once\n#define FRAC_GIT_COMMIT \"${commit}\"\n")
set(old "")
if(EXISTS "${OUT}")
    file(READ "${OUT}" old)
endif()
if(NOT old STREQUAL content)
    file(WRITE "${OUT}" "${content}")
endif()
