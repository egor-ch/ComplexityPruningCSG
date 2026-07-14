#include <gtest/gtest.h>

// The benchmarks are expressed as GoogleTest cases that emit CSV measurements.
// Run a single benchmark with, e.g.:  ./query_benchmark --gtest_filter='*'
int main(int argc, char** argv) {
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
