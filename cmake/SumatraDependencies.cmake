# Third-party dependencies.
#
#   Qt   6.x    found on CMAKE_PREFIX_PATH (official Qt installer or aqtinstall)
#   VTK  9.7.x  found on CMAKE_PREFIX_PATH (build it with the project in deps/)
#   GEL  0.8.x  fetched from GitHub at configure time
#
# To build against a local GEL checkout instead of downloading it, configure with
#   -DFETCHCONTENT_SOURCE_DIR_GEL=C:/path/to/GEL

find_package(Qt6 6.5 REQUIRED COMPONENTS Core Gui Widgets OpenGLWidgets)

# Keep in sync with SUMATRA_VTK_MODULES in deps/CMakeLists.txt
set(SUMATRA_VTK_MODULES
    CommonCore CommonDataModel CommonExecutionModel CommonMath CommonMisc
    CommonSystem CommonTransforms
    FiltersCore FiltersGeneral FiltersModeling FiltersPoints FiltersSources
    IOCore IOExport IOGeometry IOImage IOImport IOLegacy IOPLY IOXML IOXMLParser
    InteractionStyle InteractionWidgets
    RenderingAnnotation RenderingContextOpenGL2 RenderingCore RenderingFreeType
    RenderingGL2PSOpenGL2 RenderingOpenGL2
    GUISupportQt)

find_package(VTK 9.7 REQUIRED COMPONENTS ${SUMATRA_VTK_MODULES})
message(STATUS "Found VTK ${VTK_VERSION}, Qt ${Qt6_VERSION}")

set(SUMATRA_GEL_VERSION "v0.8.2" CACHE STRING "GEL git tag to build against")

include(FetchContent)
set(Use_GLGraphics OFF CACHE BOOL "Build GEL's OpenGL viewer (not used by Sumatra)" FORCE)
FetchContent_Declare(GEL
    GIT_REPOSITORY https://github.com/janba/GEL.git
    GIT_TAG ${SUMATRA_GEL_VERSION}
    GIT_SHALLOW TRUE
    SYSTEM
    EXCLUDE_FROM_ALL)
FetchContent_MakeAvailable(GEL)
