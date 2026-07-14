#
# Benchmarks reproducing the paper's measurements. Each is a standalone GoogleTest
# executable that evaluates the pruning/octree pipeline and writes CSV output.
#
find_package(GTest CONFIG REQUIRED)

set(CSGP_BENCHMARKS
    query_benchmark
    render_benchmark
    render_complexity_benchmark
    gears2d_benchmark
)

add_custom_target(benchmarks)

foreach(bench ${CSGP_BENCHMARKS})
    add_executable(${bench} EXCLUDE_FROM_ALL ${bench}.cpp benchmark_main.cpp)
    target_include_directories(${bench} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
    target_link_libraries(${bench} PRIVATE GTest::gtest csgp_arith ${CSGP_LIBS})
    target_compile_definitions(
        ${bench}
        PRIVATE PROJECT_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
    )
    add_dependencies(benchmarks ${bench})
endforeach()
