#include "arithmetic/revaa/revaf.hpp"

#include <gtest/gtest.h>
#include <math.h>
// #include <plplot/plplot.h>
// #include <plplot/plstream.h>

#include <bitset>
#include <fstream>
#include <memory>
#include <string>

namespace arithmetic {
namespace {
void ExpectArgsNear(const RevAF::Args& actual, const RevAF::Args& expected) {
    EXPECT_DOUBLE_EQ(actual.f, expected.f);
    EXPECT_DOUBLE_EQ(actual.ex, expected.ex);
    EXPECT_DOUBLE_EQ(actual.ey, expected.ey);
    EXPECT_DOUBLE_EQ(actual.ez, expected.ez);
    EXPECT_DOUBLE_EQ(actual.e_err, expected.e_err);
}

TEST(RevAFTest, Constructors) {
    EXPECT_EQ(RevAF().args(), RevAF::Args({0, 0, 0, 0, 0}));
    EXPECT_EQ(RevAF(1).args(), RevAF::Args({1, 0, 0, 0, 0}));

    ExpectArgsNear(RevAF(IntervalParams{1.1, 4.3, 0}).args(), RevAF::Args({2.7, 0, 0, 0, 1.6}));
    ExpectArgsNear(RevAF(IntervalParams{1.1, 4.3, 1}).args(), RevAF::Args({2.7, 1.6, 0, 0, 0}));
    ExpectArgsNear(RevAF(IntervalParams{1.1, 4.3, 2}).args(), RevAF::Args({2.7, 0, 1.6, 0, 0}));
    ExpectArgsNear(RevAF(IntervalParams{1.1, 4.3, 3}).args(), RevAF::Args({2.7, 0, 0, 1.6, 0}));

    EXPECT_EQ(
        RevAF(RevAF::Args{5, 0.1, 4.3, -2.1, -3.5}).args(), RevAF::Args({5, 0.1, 4.3, -2.1, 3.5}));

    const RevAF af({5, 0.1, 4.3, -2.1, -3.5});
    const double alpha = 0.5;
    const double dzeta = -2.1;
    const double delta = -0.25;
    RevAF::Args result_args(
        {alpha * af.args().f + dzeta, alpha * af.args().ex, alpha * af.args().ey,
         alpha * af.args().ez, std::abs(alpha) * af.args().e_err + std::abs(delta)});
    ExpectArgsNear(RevAF(af, alpha, dzeta, delta).args(), result_args);
}

TEST(RevAFTest, IntervalMethods) {
    EXPECT_DOUBLE_EQ(RevAF({5, 0.1, 4.3, -2.1, -3.5}).lower(), -5);
    EXPECT_DOUBLE_EQ(RevAF({5, 0.1, 4.3, -2.1, -3.5}).upper(), 15);
    EXPECT_DOUBLE_EQ(RevAF({5, 0.1, 4.3, -2.1, -3.5}).radius(), 10);
}

TEST(RevAFTest, ArithmeticOperations) {
    RevAF af({1, 2, 3, 4, 5});
    af += -af;
    ExpectArgsNear(af.args(), RevAF::Args({0, 0, 0, 0, 10}));
    af -= RevAF({1, 2, 3, 4, 10});
    ExpectArgsNear(af.args(), RevAF::Args({-1, -2, -3, -4, 20}));
    af = af + RevAF({-1, -2, -3, -4, 20});
    ExpectArgsNear(af.args(), RevAF::Args({-2, -4, -6, -8, 40}));
    af = af - RevAF({-2, -4, -6, -8, 40});
    ExpectArgsNear(af.args(), RevAF::Args({0, 0, 0, 0, 80}));

    af = RevAF({1, 2, 3, 4, 5});
    RevAF rhs({2, 3, 4, 5, 6});

    ExpectArgsNear((af * rhs).args(), RevAF::Args({21, 7, 10, 13, 249}));
    // TODO: write test for division operation
}

TEST(RevAFTest, ComparisonOperators) {
    RevAF af1({1, 1, 0, 0, 0});
    RevAF af2({3, 1, 0, 0, 0});
    RevAF af3({1, 0.5, 0, 0, 0});
    EXPECT_TRUE(af1 <= af2);
    EXPECT_TRUE(af2 >= af1);
    EXPECT_TRUE(af3 < af2);
    EXPECT_TRUE(af2 > af3);
    EXPECT_TRUE(af1 == af1);
}

TEST(RevAFTest, MixedArithmetic) {
    RevAF af1({1, 1, 0, 0, 1});
    EXPECT_EQ((af1 * 2.).args(), RevAF::Args({2, 2, 0, 0, 2}));
    EXPECT_EQ((-2. * af1).args(), RevAF::Args({-2, -2, 0, 0, 2}));
    EXPECT_EQ((2. + af1).args(), RevAF::Args({3, 1, 0, 0, 1}));
    EXPECT_EQ((af1 + 2.).args(), RevAF::Args({3, 1, 0, 0, 1}));
    EXPECT_EQ((2. - af1).args(), RevAF::Args({1, -1, 0, 0, 1}));
    EXPECT_EQ((af1 - 2.).args(), RevAF::Args({-1, 1, 0, 0, 1}));
}

TEST(RevAFTest, MathOperations) {
    RevAF af1({1, 2, 3, 4, 6});
    af1 = sqrt(af1);
    ExpectArgsNear(af1.args(), RevAF::Args({0.75, 0.5, 0.75, 1, 2}));
    RevAF af2({10, 1, 2, 2, 1});
    af2 = sqrt(af2);
    ExpectArgsNear(af2.args(), RevAF::Args({37. / 12, 1. / 6, 1. / 3, 1. / 3, 0.25}));
    RevAF af3(0);
    af3 = sqrt(af3);
    ExpectArgsNear(af3.args(), RevAF::Args({0, 0, 0, 0}));
    // TODO: write test for sine function
}

} // namespace
} // namespace arithmetic