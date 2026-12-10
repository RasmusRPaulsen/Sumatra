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
    dialogs/processdlgs.cpp         dialogs/processdlgs.h
    desktopintegration.cpp          desktopintegration.h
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

# ---------------------------------------------------------------------------
# Installation
#
# Everything Sumatra needs at run time is installed under the component
# "Sumatra", so that third-party install rules (GEL's) stay out of packages:
#
#   cmake --install build/release --component Sumatra --prefix <dir>
#
# Layout:  bin/      Sumatra, settings, VTK libraries (Windows: also Qt and VC runtime)
#          lib/      VTK libraries (Linux)
#          share/    desktop file and icon (Linux), licenses
#
# The Windows installer and the Linux AppImage are built from this
# (see cmake/SumatraPackaging.cmake and .github/workflows/build.yml).
# ---------------------------------------------------------------------------
include(GNUInstallDirs)

if(UNIX AND NOT APPLE)
    set_target_properties(Sumatra PROPERTIES INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
endif()

install(TARGETS Sumatra
    RUNTIME_DEPENDENCY_SET sumatra_runtime_deps
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Sumatra
    BUNDLE DESTINATION . COMPONENT Sumatra)

# VTK libraries (and their dependencies), found next to VTK::CommonCore.
# Qt is left out here: windeployqt (Windows) or linuxdeploy (Linux) adds it
# together with its plugins. System libraries are left out as well.
get_target_property(_vtk_core_location VTK::CommonCore IMPORTED_LOCATION_RELEASE)
if(NOT _vtk_core_location)
    get_target_property(_vtk_core_location VTK::CommonCore IMPORTED_LOCATION)
endif()
get_filename_component(_vtk_library_dir "${_vtk_core_location}" DIRECTORY)

install(RUNTIME_DEPENDENCY_SET sumatra_runtime_deps
    DIRECTORIES "${_vtk_library_dir}"
    PRE_EXCLUDE_REGEXES
        "^api-ms-" "^ext-ms-"           # Windows API sets
        "^[Qq]t6" "^libQt6" "^libicu"   # Qt, deployed separately
    POST_EXCLUDE_REGEXES
        ".*[Ss]ystem32/.*"              # Windows system DLLs
        "^/lib/" "^/lib64/" "^/usr/lib" # Linux system libraries
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Sumatra
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Sumatra)

install(FILES "${PROJECT_SOURCE_DIR}/resources/settings/SumatraSettings.json"
    DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT Sumatra)

# Licenses and changelog
set(_sumatra_docdir "${CMAKE_INSTALL_DATADIR}/doc/sumatra")
install(FILES
        "${PROJECT_SOURCE_DIR}/LICENSE"
        "${PROJECT_SOURCE_DIR}/CHANGELOG.md"
        "${PROJECT_SOURCE_DIR}/resources/licenses/THIRD_PARTY_NOTICES.md"
        "${PROJECT_SOURCE_DIR}/resources/licenses/LGPL-3.0.txt"
        "${PROJECT_SOURCE_DIR}/resources/licenses/GPL-3.0.txt"
        "${PROJECT_SOURCE_DIR}/resources/licenses/GEL-LICENSE.md"
    DESTINATION "${_sumatra_docdir}" COMPONENT Sumatra)
if(EXISTS "${VTK_PREFIX_PATH}/share/licenses/VTK")
    install(DIRECTORY "${VTK_PREFIX_PATH}/share/licenses/VTK/"
        DESTINATION "${_sumatra_docdir}/VTK" COMPONENT Sumatra)
endif()

if(WIN32)
    # Qt libraries, plugins (platform, styles, image formats) via windeployqt
    qt_generate_deploy_app_script(
        TARGET Sumatra
        OUTPUT_SCRIPT _sumatra_qt_deploy_script
        NO_TRANSLATIONS
        NO_COMPILER_RUNTIME)
    install(SCRIPT "${_sumatra_qt_deploy_script}" COMPONENT Sumatra)

    # Visual C++ runtime, installed next to Sumatra.exe (app-local deployment)
    set(CMAKE_INSTALL_SYSTEM_RUNTIME_DESTINATION ${CMAKE_INSTALL_BINDIR})
    set(CMAKE_INSTALL_SYSTEM_RUNTIME_COMPONENT Sumatra)
    include(InstallRequiredSystemLibraries)
elseif(UNIX AND NOT APPLE)
    install(FILES "${PROJECT_SOURCE_DIR}/resources/linux/sumatra.desktop"
        DESTINATION "${CMAKE_INSTALL_DATADIR}/applications" COMPONENT Sumatra)
    install(FILES "${PROJECT_SOURCE_DIR}/resources/icons/SumatraNewIcon.png"
        DESTINATION "${CMAKE_INSTALL_DATADIR}/icons/hicolor/256x256/apps"
        RENAME sumatra.png COMPONENT Sumatra)
endif()
