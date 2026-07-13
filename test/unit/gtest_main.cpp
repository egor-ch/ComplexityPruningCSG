#include <gtest/gtest.h>

#include <hpx/hpx_main.hpp> // IWYU pragma: keep

int main(int argc, char** argv) {
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
