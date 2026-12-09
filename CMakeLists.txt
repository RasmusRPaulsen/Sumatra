cmake_minimum_required(VERSION 3.28)

# CMake 4.x: normalise paths before matching runtime-dependency exclude patterns
if(POLICY CMP0207)
    cmake_policy(SET CMP0207 NEW)
endif()

# The version number lives here and only here. Everything else (window title,
# About box, Windows file properties, installer, release notes) is generated
# from it. See docs/RELEASING.md.
project(Sumatra
    VERSION 0.3.0
    DESCRIPTION "Surface Manipulation and Transformation Toolkit"
    HOMEPAGE_URL "https://github.com/RasmusRPaulsen/Sumatra"
    LANGUAGES CXX)

if(PROJECT_SOURCE_DIR STREQUAL PROJECT_BINARY_DIR)
    message(FATAL_ERROR "In-source builds are not supported. Use a preset: cmake --preset release")
endif()

if(WIN32)
    enable_language(RC)  # Icon and version resource
endif()

list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake")

# GEL requires C++20
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(SUMATRA_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)
option(SUMATRA_BUILD_TESTS "Build the automated tests" ON)

include(SumatraCompilerOptions)
include(SumatraVersion)
include(SumatraDependencies)

add_subdirectory(src)

if(SUMATRA_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

include(SumatraPackaging)
