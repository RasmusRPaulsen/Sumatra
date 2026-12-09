set(SUMATRA_APP_SOURCES
    main.cpp
    mainwindow.cpp mainwindow.h mainwindow.ui
    scenewidget.cpp scenewidget.h
    dialogs/computenormalsdlg.cpp   dialogs/computenormalsdlg.h   dialogs/computenormalsdlg.ui
    dialogs/connectivitydlg.cpp     dialogs/connectivitydlg.h     dialogs/connectivitydlg.ui
    dialogs/createprimitivedlg.cpp  dialogs/createprimitivedlg.h  dialogs/createprimitivedlg.ui
    dialogs/decimatedlg.cpp         dialogs/decimatedlg.h         dialogs/decimatedlg.ui
    dialogs/featureedgesdlg.cpp     dialogs/featureedgesdlg.h     dialogs/featureedgesdlg.ui
    dialogs/manipulateobjectdlg.cpp dialogs/manipulateobjectdlg.h dialogs/manipulateobjectdlg.ui
    dialogs/objectpropertiesdlg.cpp dialogs/objectpropertiesdlg.h dialogs/objectpropertiesdlg.ui
    dialogs/savefiledlg.cpp         dialogs/savefiledlg.h         dialogs/savefiledlg.ui
    dialogs/smoothdlg.cpp           dialogs/smoothdlg.h           dialogs/smoothdlg.ui
    dialogs/subdividedlg.cpp        dialogs/subdividedlg.h        dialogs/subdividedlg.ui
    "${PROJECT_SOURCE_DIR}/resources/resources.qrc")

if(WIN32)
    # Icon plus version information shown in the file's Properties > Details tab
    set(SUMATRA_ICON_FILE "${PROJECT_SOURCE_DIR}/resources/windows/SumatraNewIcon.ico")
    configure_file(
        "${PROJECT_SOURCE_DIR}/resources/windows/Sumatra.rc.in"
        "${CMAKE_CURRENT_BINARY_DIR}/Sumatra.rc"
        @ONLY)
    list(APPEND SUMATRA_APP_SOURCES "${CMAKE_CURRENT_BINARY_DIR}/Sumatra.rc")
endif()

add_executable(Sumatra WIN32 MACOSX_BUNDLE ${SUMATRA_APP_SOURCES})

set_target_properties(Sumatra PROPERTIES
    AUTOMOC ON
    AUTOUIC ON
    AUTORCC ON)

target_include_directories(Sumatra PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/dialogs")

target_link_libraries(Sumatra PRIVATE
    Sumatra::core
    Sumatra::version
    VTK::GUISupportQt
    VTK::RenderingOpenGL2
    VTK::RenderingFreeType
    VTK::RenderingContextOpenGL2
    VTK::RenderingGL2PSOpenGL2
    Qt6::Widgets
    Qt6::OpenGLWidgets)

sumatra_target_defaults(Sumatra)

# Register VTK's rendering implementations (OpenGL, FreeType, ...) with its object
# factories in every target that creates VTK rendering objects.
vtk_module_autoinit(
    TARGETS Sumatra sumatra_core sumatra_geometry
    MODULES ${VTK_LIBRARIES})

# Make the build tree runnable: settings file and (on Windows) VTK and Qt DLLs
# next to the executable.
add_custom_command(TARGET Sumatra POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "${PROJECT_SOURCE_DIR}/resources/settings/SumatraSettings.json"
        "$<TARGET_FILE_DIR:Sumatra>"
    COMMAND_EXPAND_LISTS)
if(WIN32)
    add_custom_command(TARGET Sumatra POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_RUNTIME_DLLS:Sumatra> "$<TARGET_FILE_DIR:Sumatra>"
        COMMAND_EXPAND_LISTS)

    # Qt looks for its plugins (platform, image formats, styles) relative to
    # Qt6Core.dll. With the DLLs copied here, point it back to the Qt
    # installation. Build tree only: installed copies get the plugins from
    # windeployqt instead.
    file(GENERATE
        OUTPUT "$<TARGET_FILE_DIR:Sumatra>/qt.conf"
        CONTENT "[Paths]\nPrefix=${QT6_INSTALL_PREFIX}\n")
endif()

# Installation. Packaging (Windows installer, Linux AppImage) builds on this.
include(GNUInstallDirs)
install(TARGETS Sumatra
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Sumatra
    BUNDLE DESTINATION . COMPONENT Sumatra)
install(FILES "${PROJECT_SOURCE_DIR}/resources/settings/SumatraSettings.json"
    DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Sumatra)
