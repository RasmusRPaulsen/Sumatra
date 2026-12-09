add_library(sumatra_core STATIC
    3DScene.cpp
    Process3DData.cpp
    SumatraSettings.cpp
    SurfaceProperties.cpp)
add_library(Sumatra::core ALIAS sumatra_core)

target_include_directories(sumatra_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")

target_link_libraries(sumatra_core
    PUBLIC
        Sumatra::geometry
        Sumatra::version
        VTK::IOExport
        VTK::InteractionStyle VTK::InteractionWidgets
        VTK::RenderingAnnotation VTK::RenderingCore
        Qt6::Core
    PRIVATE
        # TODO: core should report errors to the app instead of showing message boxes
        Qt6::Widgets)

sumatra_target_defaults(sumatra_core)
