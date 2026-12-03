#
# Preamble
#
cmake_minimum_required(VERSION 3.18)
project(
    csgp
    VERSION 0.0.1
    LANGUAGES CXX
)

#
# Project wide setup
#
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED YES)
set(CMAKE_CXX_EXTENSIONS NO)
set(CMAKE_COLOR_DIAGNOSTICS YES)
add_compile_options(-Wall -Wextra -pedantic -Wold-style-cast -Wconversion)
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    # These diagnostics give false positives when used with GCC.
    add_compile_options(-Wshadow -Wnon-virtual-dtor)
endif()

set(CSGP_SOURCE_DIR "${PROJECT_SOURCE_DIR}/src")
include_directories("${CSGP_SOURCE_DIR}")
set(CSGP_CMAKE_MODULE_DIR "${PROJECT_SOURCE_DIR}/cmake")
list(APPEND CMAKE_MODULE_PATH "${CSGP_CMAKE_MODULE_DIR}")

# Set the default build type if not specified
include(BuildType)

# Guard against in-source builds
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
    message(FATAL_ERROR "In-source builds are prohibited. Remove CMakeCache.txt and CMakeFiles/.")
endif()

#
# Options
#
option(CSGP_CHECK "Perform analysis of C++ code" ON)
option(CSGP_DOCUMENTATION "Generate documentation" OFF)
option(CSGP_TEST "Build tests" ON)
option(CSGP_BENCHMARK "Build benchmarks" ON)
option(CSGP_COVERAGE "Enable code coverage" OFF)
option(CSGP_WARN_AS_ERROR "Make all warnings into errors" OFF)
option(CSGP_MARCH_NATIVE "Optimize code for the host processor" ON)
option(CSGP_BUILD_ANALYSIS "Use ClangBuildAnalyzer" OFF)

#
# Suppress some annoying warnings
#
set(IGNORE_ME "${CMAKE_POLICY_DEFAULT_CMP0091}") # from Conan
# cmake-lint: disable=C0103
set(Boost_NO_WARN_NEW_VERSIONS 1) # from Boost

#
# Dependencies
#
if(CSGP_TEST OR CSGP_BENCHMARK)
    find_package(Boost REQUIRED)
    find_package(Eigen3 CONFIG REQUIRED)
    find_package(fmt CONFIG REQUIRED)
    find_package(range-v3 CONFIG REQUIRED)
    find_package(yaml-cpp CONFIG REQUIRED)

    set(CSGP_LIBS Boost::headers Eigen3::Eigen fmt::fmt range-v3::range-v3 yaml-cpp::yaml-cpp)
endif()

#
# Configure project-wide compiler flags
#
if(CSGP_WARN_AS_ERROR)
    add_compile_options(-Werror -pedantic-errors)
endif()

if(CSGP_MARCH_NATIVE)
    include(MarchNative)
endif()

if(CSGP_CHECK)
    # Should be included before the definition of a executable/library target
    include(CodeAnalysis)
endif()

# Enable the deprecated feature-test macro for range-v3 library
add_compile_definitions(__cpp_coroutines=201703L)
add_compile_definitions("$<$<PLATFORM_ID:Darwin>:_LIBCPP_TEMPLATE_VIS=>")

#
# Arithmetic backends (interval / affine / revised-affine) are compiled once and shared
# by the test and benchmark targets.
#
if(CSGP_TEST OR CSGP_BENCHMARK)
    add_library(
        csgp_arith STATIC
        "${CSGP_SOURCE_DIR}/arithmetic/aa/aa_aafapprox.cpp"
        "${CSGP_SOURCE_DIR}/arithmetic/aa/aa_aafarithm.cpp"
        "${CSGP_SOURCE_DIR}/arithmetic/aa/aa_aafcommon.cpp"
        "${CSGP_SOURCE_DIR}/arithmetic/aa/aa_aaftrigo.cpp"
        "${CSGP_SOURCE_DIR}/arithmetic/aa/aa_interval.cpp"
        "${CSGP_SOURCE_DIR}/arithmetic/aa/aa_rounding.cpp"
        "${CSGP_SOURCE_DIR}/arithmetic/revaa/revaf.cpp"
    )
    target_link_libraries(csgp_arith PUBLIC ${CSGP_LIBS})
endif()

#
# Build targets
#
if(CSGP_DOCUMENTATION)
    add_subdirectory(doc/doxygen EXCLUDE_FROM_ALL)
endif()

if(CSGP_TEST)
    add_subdirectory(test/unit EXCLUDE_FROM_ALL)
endif()

if(CSGP_BENCHMARK)
    add_subdirectory(benchmarks EXCLUDE_FROM_ALL)
endif()
