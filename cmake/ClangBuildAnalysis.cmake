#
# Analyze build performance using ClangBuildAnalyzer
#
# See https://github.com/aras-p/ClangBuildAnalyzer
#

# Add a recipe for running ClangBuildAnalyzer
function(enable_clang_build_analysis target)
    set(prefix ARG)
    set(no_value_args)
    set(single_value_args)
    set(multi_value_args DEPENDS TARGETS)
    cmake_parse_arguments(
        ${prefix} "${no_value_args}" "${one_value_args}" "${multi_value_args}" ${ARGN}
    )

    find_program(CLANG_BUILD_ANALYZER_COMMAND ClangBuildAnalyzer)
    if(NOT CLANG_BUILD_ANALYZER_COMMAND)
        message(FATAL_ERROR "ClangBuildAnalyzer not found!")
    endif()
    foreach(target IN LISTS ARG_TARGETS)
        build_analysis_append_options(${target})
    endforeach()
    set(path ${target})

    add_custom_target(
        ${target}
        COMMAND "${CMAKE_COMMAND}" -E make_directory "${PROJECT_BINARY_DIR}/${path}"
        COMMAND "${CLANG_BUILD_ANALYZER_COMMAND}" --all . "${path}/FullCapture.bin"
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
        DEPENDS ${ARG_DEPENDS}
        COMMENT "Running ClangBuildAnalyzer to analyze build performance."
    )
endfunction()

# Add special compiler options for build analysis
function(build_analysis_append_options target)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        set(options "-ftime-trace")
        message(STATUS "Appending compiler options for build analysis: ${options}")
        target_compile_options(${target} BEFORE PRIVATE ${options})
    else()
        message(FATAL_ERROR "ClangBuildAnalyzer works with clang compiler only.")
    endif()
endfunction()
