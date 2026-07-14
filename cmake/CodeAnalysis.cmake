#
# Perform various static or compile time analysis of C++ code.
#

#
# Generate clang compilation database `compile_commands.json`. It is required for clang-tidy,
# cppcheck, include-what-you-used and others.
#
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

#
# Check whether all linked libraries are really used. This option adds `-Wl,--no-as-needed` to
# compiler flags and run `ldd -u -r` for executables.
#
if(UNIX AND NOT APPLE)
    message(STATUS "Adding 'Link What You Use' checker.")
    set(CMAKE_LINK_WHAT_YOU_USE TRUE)
endif()

#
# The built-in static checks are too noisy and slow, therefore they are disabled by default.
#
if(NOT CSGP_FORCE_EMBEDDED_CHECKS)
    return()
endif()

#
# Run `cppcheck` for all targets.
#
find_program(CMAKE_CXX_CPPCHECK cppcheck)
if(CMAKE_CXX_CPPCHECK)
    list(
        APPEND
        CMAKE_CXX_CPPCHECK
        --enable=warning,style,performance,portability
        --inline-suppr
        --inconclusive
        --suppress=syntaxError
        --suppress-xml=${CMAKE_SOURCE_DIR}/tools/ci/cppcheck-suppressions.xml
    )
else()
    message(WARNING "Utility `cppcheck` has not found.")
    unset(CMAKE_CXX_CPPCHECK CACHE)
endif()

#
# Run `include-what-you-use` for all targets.
#
find_program(CMAKE_CXX_INCLUDE_WHAT_YOU_USE NAMES iwyu include-what-you-use)
if(CMAKE_CXX_INCLUDE_WHAT_YOU_USE)
    list(
        APPEND
        CMAKE_CXX_INCLUDE_WHAT_YOU_USE
        -Xiwyu
        --max_line_length=200
        -Xiwyu
        --cxx17ns
        -Xiwyu
        --mapping_file=${CMAKE_SOURCE_DIR}/tools/ci/iwyu_mapping.imp
        -Xiwyu
        --check_also=*.hpp
    )
else()
    message(WARNING "Utility `include-what-you-use` has not found.")
    unset(CMAKE_CXX_INCLUDE_WHAT_YOU_USE CACHE)
endif()

#
# Run `clang-tidy` for all targets.
#
find_program(CMAKE_CXX_CLANG_TIDY NAMES clang-tidy)
if(CMAKE_CXX_CLANG_TIDY)
    list(APPEND CMAKE_CXX_CLANG_TIDY -warnings-as-errors=-* --use-color)
else()
    message(WARNING "Utility `clang-tidy` has not found.")
    unset(CMAKE_CXX_CLANG_TIDY CACHE)
endif()
