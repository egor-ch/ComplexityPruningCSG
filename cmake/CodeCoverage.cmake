#
# Utilities for generating code coverage report.
#
# The developed `gcovr` support is motivated by the analogous module, written by Lars Bilke:
# https://github.com/bilke/cmake-modules/blob/master/CodeCoverage.cmake
#
# The present module is completely rewritten and relies on some features introduced in CMake 3.13.
#

# Add a recipe for code coverage generation
function(coverage_add_gcovr target)
    set(prefix ARG)
    set(no_value_args)
    set(single_value_args)
    set(multi_value_args DEPENDS TARGETS EXCLUDES)
    cmake_parse_arguments(
        ${prefix} "${no_value_args}" "${one_value_args}" "${multi_value_args}" ${ARGN}
    )

    #
    # Configure variables.
    #
    find_program(GCOVR_COMMAND gcovr)
    if(NOT GCOVR_COMMAND)
        message(FATAL_ERROR "gcovr not found!")
    endif()
    foreach(target IN LISTS ARG_TARGETS)
        coverage_append_options(${target})
    endforeach()
    foreach(exclude ${ARG_EXCLUDES})
        list(APPEND excludes -e "${exclude}")
    endforeach()
    set(path ${target})

    #
    # Configure targets.
    #
    add_custom_target(
        ${target}
        COMMAND "${CMAKE_COMMAND}" -E make_directory "${PROJECT_BINARY_DIR}/${path}"
        COMMAND "${GCOVR_COMMAND}" --html --html-details --print-summary -r "${PROJECT_SOURCE_DIR}"
                --exclude-noncode-lines ${excludes} -o "${path}/index.html" "${PROJECT_BINARY_DIR}"
        COMMAND ${CMAKE_COMMAND} -E cmake_echo_color --cyan
                "Open ${PROJECT_BINARY_DIR}/${path}/index.html to view the code coverage report."
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
        DEPENDS ${ARG_DEPENDS}
        COMMENT "Running gcovr to generate a code coverage report."
    )
endfunction()

# Add special compiler options for code coverage analysis
function(coverage_append_options target)
    get_property(is_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
    if(NOT is_multi_config AND NOT CMAKE_BUILD_TYPE STREQUAL Debug)
        message(WARNING "Code coverage results for an optimized build may be misleading.")
    endif()
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        set(options "--coverage")
        message(STATUS "Appending code coverage compiler options: ${options}")
        target_compile_options(${target} BEFORE PRIVATE ${options})
        target_link_options(${target} BEFORE PRIVATE ${options})
    else()
        message(FATAL_ERROR "Code coverage is not supported for this compiler.")
    endif()
endfunction()
