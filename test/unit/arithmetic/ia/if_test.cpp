#include "arithmetic/ia/if.hpp"

#include <gtest/gtest.h>
#include <math.h>

#include <bitset>
#include <fstream>
#include <memory>
#include <string>

namespace arithmetic {
namespace {
    TEST(IFTest, Constructor) {
        IF if_1(IntervalParams({1, 2, 3}));
        IF if_2(IntervalParams({1, 2, 0}));
        EXPECT_EQ(if_1.lower(), if_2.lower());
        EXPECT_EQ(if_1.upper(), if_2.upper());
    }

} // namespace
} // namespace arithmetic