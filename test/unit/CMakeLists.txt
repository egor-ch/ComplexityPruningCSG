include(GoogleTest)

add_executable(unit_tests gtest_main.cpp)

add_subdirectory(geometry_kernel)
add_subdirectory(arithmetic)

find_package(GTest CONFIG REQUIRED)

target_link_libraries(
    unit_tests
    PRIVATE GTest::gtest csgp_arith ${CSGP_LIBS}
)

target_compile_definitions(
    unit_tests
    PRIVATE PROJECT_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

#
# Configure `make test` command.
#
enable_testing()
add_custom_target(
    test
    COMMAND ./unit_tests --gtest_brief=1
    DEPENDS unit_tests
    COMMENT "Running unit tests"
)

#
# Configure `make coverage` command.
#
if(CSGP_COVERAGE)
    include(CodeCoverage)
    coverage_add_gcovr(
        coverage
        DEPENDS test
        TARGETS unit_tests
        EXCLUDES "${CMAKE_SOURCE_DIR}/test" "$ENV{CONAN_HOME}" "vcpkg_installed"
    )
endif()

#
# Configure `make build_analysis` command.
#
if(CSGP_BUILD_ANALYSIS)
    include(ClangBuildAnalysis)
    enable_clang_build_analysis(build_analysis DEPENDS unit_tests TARGETS unit_tests)
endif()
