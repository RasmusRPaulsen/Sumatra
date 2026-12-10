# Builds Sumatra's third-party libraries that have no up-to-date binaries:
# currently VTK, with only the modules Sumatra uses and Qt support enabled.
#
# Qt itself is not built here. Install it with the official Qt installer
# (or aqtinstall in CI) and point CMAKE_PREFIX_PATH at it.
#
#   cd deps
#   cmake --preset release           (needs QTDIR set, e.g. C:/Qt/6.8.3/msvc2022_64)
#   cmake --build --preset release   (builds and installs VTK)
#
# The result is installed to build/deps/<config>/install, which the Sumatra
# presets pick up automatically. Takes 10-20 minutes the first time.
# Use the debug preset as well if you want Debug builds of Sumatra on Windows.

cmake_minimum_required(VERSION 3.28)
project(SumatraDependencies LANGUAGES C CXX)

include(ExternalProject)

set(SUMATRA_VTK_VERSION "v9.7.2" CACHE STRING "VTK git tag to build")

# Keep in sync with SUMATRA_VTK_MODULES in cmake/SumatraDependencies.cmake
set(SUMATRA_VTK_MODULES
    CommonCore CommonDataModel CommonExecutionModel CommonMath CommonMisc
    CommonSystem CommonTransforms
    FiltersCore FiltersGeneral FiltersModeling FiltersPoints FiltersSources
    IOCore IOExport IOGeometry IOImage IOImport IOLegacy IOPLY IOXML IOXMLParser
    InteractionStyle InteractionWidgets
    RenderingAnnotation RenderingContextOpenGL2 RenderingCore RenderingFreeType
    RenderingGL2PSOpenGL2 RenderingOpenGL2
    GUISupportQt)

# Build only what is asked for; VTK resolves the modules these depend on.
set(_vtk_module_args)
foreach(_group StandAlone Rendering Imaging MPI Qt Views Web)
    list(APPEND _vtk_module_args -DVTK_GROUP_ENABLE_${_group}:STRING=DONT_WANT)
endforeach()
foreach(_module IN LISTS SUMATRA_VTK_MODULES)
    list(APPEND _vtk_module_args -DVTK_MODULE_ENABLE_VTK_${_module}:STRING=YES)
endforeach()

# A list can't pass through ExternalProject as-is, so use | as separator
string(REPLACE ";" "|" _prefix_path "${CMAKE_PREFIX_PATH}")

ExternalProject_Add(vtk
    GIT_REPOSITORY https://gitlab.kitware.com/vtk/vtk.git
    GIT_TAG ${SUMATRA_VTK_VERSION}
    GIT_SHALLOW TRUE
    GIT_PROGRESS TRUE
    UPDATE_DISCONNECTED TRUE
    LIST_SEPARATOR |
    CMAKE_ARGS
        -DCMAKE_INSTALL_PREFIX:PATH=${CMAKE_INSTALL_PREFIX}
        -DCMAKE_BUILD_TYPE:STRING=${CMAKE_BUILD_TYPE}
        -DCMAKE_PREFIX_PATH:STRING=${_prefix_path}
        -DBUILD_SHARED_LIBS:BOOL=ON
        -DVTK_BUILD_TESTING:STRING=OFF
        -DVTK_BUILD_EXAMPLES:BOOL=OFF
        -DVTK_BUILD_DOCUMENTATION:BOOL=OFF
        -DVTK_WRAP_PYTHON:BOOL=OFF
        -DVTK_QT_VERSION:STRING=6
        -DVTK_ENABLE_REMOTE_MODULES:BOOL=OFF
        ${_vtk_module_args})
