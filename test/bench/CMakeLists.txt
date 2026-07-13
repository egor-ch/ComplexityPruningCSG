find_package(benchmark CONFIG REQUIRED)

add_executable(benchmarks benchmark_main.cpp)

target_link_libraries(
    benchmarks
    PRIVATE benchmark::benchmark HPX::wrap_main ${WLT_LIBS}
)

#
# Configure `make bench` command.
#
enable_testing()
add_custom_target(
    bench
    COMMAND "${MPIEXEC_EXECUTABLE}" -np ${N_LOCALITIES} --allow-run-as-root ./benchmarks
            --hpx:threads=${N_THREADS}
    DEPENDS benchmarks
    COMMENT "Running benchmarks"
)
