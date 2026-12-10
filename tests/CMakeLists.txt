# Automated tests, run with:  ctest --preset release
# They run without a window, so they also work in CI.

add_executable(test_scene test_scene.cpp)
target_link_libraries(test_scene PRIVATE
    Sumatra::core
    VTK::FiltersSources
    VTK::IOXML
    VTK::RenderingOpenGL2
    VTK::RenderingFreeType
    VTK::RenderingContextOpenGL2
    VTK::RenderingGL2PSOpenGL2)
target_compile_definitions(test_scene PRIVATE
    SUMATRA_TEST_OUTPUT_DIR="${CMAKE_CURRENT_BINARY_DIR}"
    SUMATRA_DEFAULT_SETTINGS="${PROJECT_SOURCE_DIR}/resources/settings/SumatraSettings.json")
sumatra_target_defaults(test_scene)

vtk_module_autoinit(TARGETS test_scene MODULES ${VTK_LIBRARIES})

if(WIN32)
    # VTK and Qt DLLs next to the test, like for the application
    add_custom_command(TARGET test_scene POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_RUNTIME_DLLS:test_scene> "$<TARGET_FILE_DIR:test_scene>"
        COMMAND_EXPAND_LISTS)
endif()

add_test(NAME scene COMMAND test_scene)
