# Generates SumatraVersion.h from the project version and the git state.
#
#   SUMATRA_GIT_HASH      short commit hash, e.g. 82bc261
#   SUMATRA_GIT_DESCRIBE  e.g. v0.3.0, v0.3.0-4-g82bc261 or v0.3.0-dirty
#
# These are read at configure time. CMake re-configures automatically when
# HEAD or the index changes, so the values stay current for local builds.

set(SUMATRA_GIT_HASH "unknown")
set(SUMATRA_GIT_DESCRIBE "v${PROJECT_VERSION}")

find_package(Git QUIET)
if(GIT_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/.git")
    execute_process(
        COMMAND "${GIT_EXECUTABLE}" rev-parse --short HEAD
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
        OUTPUT_VARIABLE _hash OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE _hash_result ERROR_QUIET)
    if(_hash_result EQUAL 0)
        set(SUMATRA_GIT_HASH "${_hash}")
    endif()

    execute_process(
        COMMAND "${GIT_EXECUTABLE}" describe --tags --match "v[0-9]*" --dirty --always
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
        OUTPUT_VARIABLE _describe OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE _describe_result ERROR_QUIET)
    if(_describe_result EQUAL 0)
        set(SUMATRA_GIT_DESCRIBE "${_describe}")
    endif()

    foreach(_f HEAD index)
        if(EXISTS "${PROJECT_SOURCE_DIR}/.git/${_f}")
            set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${PROJECT_SOURCE_DIR}/.git/${_f}")
        endif()
    endforeach()
endif()

string(TIMESTAMP SUMATRA_BUILD_DATE "%Y-%m-%d" UTC)

configure_file(
    "${CMAKE_CURRENT_LIST_DIR}/SumatraVersion.h.in"
    "${PROJECT_BINARY_DIR}/generated/SumatraVersion.h"
    @ONLY)

add_library(sumatra_version INTERFACE)
add_library(Sumatra::version ALIAS sumatra_version)
target_include_directories(sumatra_version INTERFACE "${PROJECT_BINARY_DIR}/generated")

message(STATUS "Sumatra ${PROJECT_VERSION} (${SUMATRA_GIT_DESCRIBE})")
