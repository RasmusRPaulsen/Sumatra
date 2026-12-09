# Packages built with CPack from the "Sumatra" install component.
#
#   Windows:  Sumatra-<version>-win64.exe  (NSIS installer)
#             Sumatra-<version>-win64.zip  (portable, unzip and run)
#   Linux:    the AppImage is built with linuxdeploy in CI, not with CPack.
#
# Build them from the build folder with:  cpack -C Release
# (needs NSIS on the PATH for the installer: https://nsis.sourceforge.io)

# Pass variable values to the generators literally (no extra escaping needed
# for the backslashes and quotes in the NSIS snippets).
set(CPACK_VERBATIM_VARIABLES ON)

set(CPACK_PACKAGE_NAME "Sumatra")
set(CPACK_PACKAGE_VENDOR "DTU Compute")
set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "${PROJECT_DESCRIPTION}")
set(CPACK_PACKAGE_HOMEPAGE_URL "${PROJECT_HOMEPAGE_URL}")
set(CPACK_PACKAGE_VERSION "${PROJECT_VERSION}")
set(CPACK_PACKAGE_INSTALL_DIRECTORY "Sumatra")
set(CPACK_PACKAGE_EXECUTABLES "Sumatra" "Sumatra")
set(CPACK_PACKAGE_DIRECTORY "${PROJECT_BINARY_DIR}/packages")

# Only package Sumatra's own install component (not GEL's headers and libraries)
set(CPACK_INSTALL_CMAKE_PROJECTS "${PROJECT_BINARY_DIR};Sumatra;Sumatra;/")

# NSIS wants a license file with an extension it can display
configure_file("${PROJECT_SOURCE_DIR}/LICENSE" "${PROJECT_BINARY_DIR}/LICENSE.txt" COPYONLY)
set(CPACK_RESOURCE_FILE_LICENSE "${PROJECT_BINARY_DIR}/LICENSE.txt")

if(WIN32)
    set(CPACK_GENERATOR "NSIS;ZIP")
    set(CPACK_PACKAGE_FILE_NAME "Sumatra-${PROJECT_VERSION}-win64")

    # Same registry key for every version, so a new version replaces the old one
    set(CPACK_PACKAGE_INSTALL_REGISTRY_KEY "Sumatra")
    set(CPACK_NSIS_ENABLE_UNINSTALL_BEFORE_INSTALL ON)

    set(CPACK_NSIS_PACKAGE_NAME "Sumatra ${PROJECT_VERSION}")
    set(CPACK_NSIS_DISPLAY_NAME "Sumatra ${PROJECT_VERSION}")
    set(CPACK_NSIS_MUI_ICON "${PROJECT_SOURCE_DIR}/resources/windows/SumatraNewIcon.ico")
    set(CPACK_NSIS_MUI_UNIICON "${PROJECT_SOURCE_DIR}/resources/windows/SumatraNewIcon.ico")
    set(CPACK_NSIS_INSTALLED_ICON_NAME "bin\\Sumatra.exe")
    set(CPACK_NSIS_URL_INFO_ABOUT "${PROJECT_HOMEPAGE_URL}")
    set(CPACK_NSIS_HELP_LINK "${PROJECT_HOMEPAGE_URL}")
    set(CPACK_NSIS_MANIFEST_DPI_AWARE ON)
    set(CPACK_CREATE_DESKTOP_LINKS "Sumatra")
    set(CPACK_NSIS_MUI_FINISHPAGE_RUN "Sumatra.exe")

    # "Open with Sumatra" for surface files
    file(READ "${PROJECT_SOURCE_DIR}/packaging/windows/nsis/install_extra.nsh" CPACK_NSIS_EXTRA_INSTALL_COMMANDS)
    file(READ "${PROJECT_SOURCE_DIR}/packaging/windows/nsis/uninstall_extra.nsh" CPACK_NSIS_EXTRA_UNINSTALL_COMMANDS)
else()
    set(CPACK_GENERATOR "TGZ")
    set(CPACK_PACKAGE_FILE_NAME "Sumatra-${PROJECT_VERSION}-linux-x86_64")
endif()

include(CPack)
