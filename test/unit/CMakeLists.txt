include(GoogleTest)

add_executable(unit_tests gtest_main.cpp)

add_subdirectory(research)
add_subdirectory(geometry_kernel)
add_subdirectory(arithmetic)
add_subdirectory(wlt)

find_package(GTest CONFIG REQUIRED)

target_link_libraries(
    unit_tests
    PRIVATE GTest::gtest HPX::wrap_main ${WLT_LIBS}
)

target_compile_definitions(
    unit_tests
    PRIVATE PROJECT_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

hpx_setup_target(unit_tests COMPONENT_DEPENDENCIES iostreams)

#
# Configure `make test` command.
#
enable_testing()
add_custom_target(
    test
    COMMAND "${CMAKE_COMMAND}" -DCMAKE_BINARY_DIR="${PROJECT_BINARY_DIR}" -P
            "${WLT_CMAKE_MODULE_DIR}/RunCleanCoverage.cmake"
    # COMMAND "${MPIEXEC_EXECUTABLE}" -np ${N_LOCALITIES} ./unit_tests
            # --hpx:threads=${N_THREADS} --gtest_brief=1
    COMMAND ./unit_tests --gtest_brief=1
    DEPENDS unit_tests
    COMMENT "Running unit tests"
)

#
# Configure `make coverage` command.
#
if(WLT_COVERAGE)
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
if(WLT_BUILD_ANALYSIS)
    include(ClangBuildAnalysis)
    enable_clang_build_analysis(build_analysis DEPENDS unit_tests TARGETS unit_tests)
endif()
