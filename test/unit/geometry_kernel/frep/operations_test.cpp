#include "geometry_kernel/frep/operations.hpp"

#include <gtest/gtest.h>

#include <cmath>

#include "arithmetic/ia/if.hpp"
#include "arithmetic/mixed_ia_revaa/mixedf.hpp"
#include "arithmetic/revaa/revaf.hpp"

namespace geometry_kernel {
namespace {

template<class T>
class OperationsTypeTest : public testing::Test {};

// TODO : Write implementation of comparison operators for AAF and add here AAF type.
using Types = ::testing::Types<double, arithmetic::IF, arithmetic::RevAF, arithmetic::MixedF>;

TYPED_TEST_SUITE(OperationsTypeTest, Types);

// TYPED_TEST(OperationsTypeTest, Evaluation) {
//     EXPECT_EQ(Union<TypeParam>()(0, 0), 0);
//     EXPECT_EQ(Union<TypeParam>()(0, 1), 2);
//     EXPECT_EQ(Union<TypeParam>()(1, 0), 2);
//     EXPECT_TRUE(
//         Union<TypeParam>()(1, 1) - (2 + sqrt(2)) <= 2 * std::numeric_limits<double>::epsilon());

//     EXPECT_EQ(Intersection<TypeParam>()(0, 0), 0);
//     EXPECT_EQ(Intersection<TypeParam>()(0, 1), 0);
//     EXPECT_EQ(Intersection<TypeParam>()(1, 0), 0);
//     EXPECT_TRUE(
//         Intersection<TypeParam>()(1, 1) - (2 - sqrt(2)) <=
//         2 * std::numeric_limits<double>::epsilon());

//     EXPECT_EQ(Negation<TypeParam>()(1), -1);
// }

TEST(OperationsTest, BitOperations) {
    const std::vector<uint32_t> bitmask = {18, 2};
    EXPECT_EQ(next_bit(bitmask, 0), 1);
    EXPECT_EQ(next_bit(bitmask, 2), 4);
    EXPECT_EQ(next_bit(bitmask, 5), 33);
    EXPECT_EQ(next_bit(bitmask, 34), 64);
    EXPECT_EQ(next_bit(bitmask, 65), 64);

    EXPECT_EQ(prev_bit(bitmask, 64), 33);
    EXPECT_EQ(prev_bit(bitmask, 32), 4);
    EXPECT_EQ(prev_bit(bitmask, 3), 1);
    EXPECT_EQ(prev_bit(bitmask, 0), -1);
}

} // namespace
} // namespace geometry_kernel