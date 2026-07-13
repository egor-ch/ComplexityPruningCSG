#include <benchmark/benchmark.h>

#include <hpx/hpx_main.hpp> // IWYU pragma: keep

int main(int argc, char* argv[]) {
    benchmark::Initialize(&argc, argv);
    benchmark::RunSpecifiedBenchmarks();
    benchmark::Shutdown();
}
