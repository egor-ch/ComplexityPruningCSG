#
# Benchmarks reproducing the paper's measurements.
#
# results_benchmark is a standalone program: it has its own main() and selects
# scenes on the command line (see `results_benchmark --help`).
#
add_custom_target(benchmarks)

set(CSGP_BENCHMARKS
    results_benchmark
)

foreach(bench ${CSGP_BENCHMARKS})
    add_executable(${bench} EXCLUDE_FROM_ALL ${bench}.cpp)
    target_include_directories(${bench} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
    target_link_libraries(${bench} PRIVATE csgp_arith ${CSGP_LIBS})
    target_compile_definitions(
        ${bench}
        PRIVATE PROJECT_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
    )
    add_dependencies(benchmarks ${bench})
endforeach()
