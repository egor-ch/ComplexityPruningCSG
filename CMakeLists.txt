#
# Preamble
#
cmake_minimum_required(VERSION 3.18)
project(
    SAFrep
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

set(WLT_SOURCE_DIR "${PROJECT_SOURCE_DIR}/src")
include_directories("${WLT_SOURCE_DIR}")
set(WLT_CMAKE_MODULE_DIR "${PROJECT_SOURCE_DIR}/cmake")
list(APPEND CMAKE_MODULE_PATH "${WLT_CMAKE_MODULE_DIR}")

# Set the default build type if not specified
include(BuildType)

# Guard against in-source builds
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
    message(FATAL_ERROR "In-source builds are prohibited. Remove CMakeCache.txt and CMakeFiles/.")
endif()

#
# Options
#
option(WLT_CHECK "Perform analysis of C++ code" ON)
option(WLT_BUILD "Build the main code" ON)
option(WLT_DOCUMENTATION "Generate documentation" OFF)
option(WLT_TEST "Build tests" ON)
option(WLT_BENCHMARK "Build benchmarks" OFF)
option(WLT_COVERAGE "Enable code coverage" OFF)
option(WLT_WARN_AS_ERROR "Make all warnings into errors" OFF)
option(WLT_MARCH_NATIVE "Optimize code for the host processor" ON)
option(WLT_BUILD_ANALYSIS "Use ClangBuildAnalyzer" OFF)

#
# Suppress some annoying warnings
#
set(IGNORE_ME "${CMAKE_POLICY_DEFAULT_CMP0091}") # from Conan
# cmake-lint: disable=C0103
set(Boost_NO_WARN_NEW_VERSIONS 1) # from Boost

#
# Dependencies
#
if(WLT_TEST
   OR WLT_BUILD
   OR WLT_BENCHMARK
)
    find_package(Boost REQUIRED)
    find_package(Eigen3 CONFIG REQUIRED)
    find_package(HPX CONFIG REQUIRED)

    find_package(fmt CONFIG REQUIRED)
    find_package(range-v3 CONFIG REQUIRED)
    find_package(yaml-cpp CONFIG REQUIRED)

    set(WLT_LIBS Boost::headers Eigen3::Eigen HPX::hpx fmt::fmt range-v3::range-v3
                 yaml-cpp::yaml-cpp
    )
endif()

#
# Configure project-wide compiler flags
#
if(WLT_WARN_AS_ERROR)
    add_compile_options(-Werror -pedantic-errors)
endif()

if(WLT_MARCH_NATIVE)
    include(MarchNative)
endif()

if(WLT_CHECK)
    # Should be included before the definition of a executable/library target
    include(CodeAnalysis)
endif()

# Enable the deprecated feature-test macro for range-v3 library
add_compile_definitions(__cpp_coroutines=201703L)

#
# Configure project-wide running options
#
if(WLT_TEST OR WLT_BENCHMARK)
    set(N_LOCALITIES
        3
        CACHE STRING "Number of localities for custom targets"
    )
    set(N_THREADS
        4
        CACHE STRING "Number of threads per locality for custom targets"
    )
    cmake_host_system_information(RESULT N_PHYSICAL_CORES QUERY NUMBER_OF_PHYSICAL_CORES)
    cmake_host_system_information(RESULT N_LOGICAL_CORES QUERY NUMBER_OF_LOGICAL_CORES)
    message(STATUS "Number of physical CPU cores: ${N_PHYSICAL_CORES}")
    message(STATUS "Number of logical CPU cores: ${N_LOGICAL_CORES}")
    message(STATUS "Number of localities: ${N_LOCALITIES}")
    message(STATUS "Number of threads per locality: ${N_THREADS}")
endif()

#
# Main build targets
#
if(WLT_BUILD)

endif()

if(WLT_DOCUMENTATION)
    add_subdirectory(doc/doxygen EXCLUDE_FROM_ALL)
endif()

if(WLT_TEST)
    add_subdirectory(test/unit EXCLUDE_FROM_ALL)
endif()

if(WLT_BENCHMARK)
    add_subdirectory(test/bench EXCLUDE_FROM_ALL)
endif()
