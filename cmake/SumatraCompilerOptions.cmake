# Common compiler settings for Sumatra's own targets (not for third-party code).

function(sumatra_target_defaults target)
    if(MSVC)
        target_compile_options(${target} PRIVATE
            /W3            # Legacy code: raise to /W4 once the warnings are cleaned up
            /permissive-   # Standards conformance
            /utf-8         # Source and execution character set
            /MP            # Parallel compilation within a target
            /Zc:__cplusplus)
        target_compile_definitions(${target} PRIVATE
            _USE_MATH_DEFINES
            NOMINMAX
            WIN32_LEAN_AND_MEAN
            _CRT_SECURE_NO_WARNINGS)
        if(SUMATRA_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE /WX)
        endif()
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra)
        if(SUMATRA_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE -Werror)
        endif()
    endif()
endfunction()
