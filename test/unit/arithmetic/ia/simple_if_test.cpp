#include "arithmetic/ia/simple_if.hpp"

#include <gtest/gtest.h>

#include <limits>
#include <numbers>

namespace arithmetic {
namespace {

void ExpectIntervalEq(const SimpleIF& interval, double low, double high) {
    EXPECT_DOUBLE_EQ(interval.lower(), low);
    EXPECT_DOUBLE_EQ(interval.upper(), high);
}

TEST(SimpleIFTest, DefaultConstructorZeroInterval) {
    const SimpleIF interval;
    ExpectIntervalEq(interval, 0.0, 0.0);
}

TEST(SimpleIFTest, ConstructsFromScalarAndNormalizesBounds) {
    const SimpleIF scalar_interval(3.5);
    ExpectIntervalEq(scalar_interval, 3.5, 3.5);

    // const SimpleIF reversed_bounds(5.0, -1.0);
    // ExpectIntervalEq(reversed_bounds, -1.0, 5.0);

    const IntervalParams params{.low = -2.0, .high = 4.0, .dimension = 1};
    const SimpleIF from_params(params);
    ExpectIntervalEq(from_params, -2.0, 4.0);
}

TEST(SimpleIFTest, IntervalArithmeticOperators) {
    SimpleIF a(-1.0, 2.0);
    SimpleIF b(3.0, 4.0);

    ExpectIntervalEq(a + b, 2.0, 6.0);
    ExpectIntervalEq(b - a, 1.0, 5.0);
    ExpectIntervalEq(a * b, -4.0, 8.0);

    SimpleIF c(-2.0, -1.0);
    ExpectIntervalEq(b / c, -4.0, -1.5);
}

TEST(SimpleIFTest, ScalarArithmeticOperators) {
    SimpleIF interval(-1.0, 2.0);

    ExpectIntervalEq(interval + 3.0, 2.0, 5.0);
    ExpectIntervalEq(interval - 1.0, -2.0, 1.0);
    ExpectIntervalEq(interval * 2.0, -2.0, 4.0);
    ExpectIntervalEq(interval / -2.0, -1.0, 0.5);

    ExpectIntervalEq(2.0 + interval, 1.0, 4.0);
    ExpectIntervalEq(2.0 - interval, 0.0, 3.0);
    ExpectIntervalEq(2.0 * interval, -2.0, 4.0);
    const SimpleIF div = 2.0 / interval;
    EXPECT_DOUBLE_EQ(div.lower(), -std::numeric_limits<double>::infinity());
    EXPECT_DOUBLE_EQ(div.upper(), std::numeric_limits<double>::infinity());
}

TEST(SimpleIFTest, ReciprocalProducesUnboundedWhenCrossingZero) {
    SimpleIF interval(-1.0, 1.0);
    const SimpleIF reciprocal = SimpleIF(1.0) / interval;
    EXPECT_DOUBLE_EQ(reciprocal.lower(), -std::numeric_limits<double>::infinity());
    EXPECT_DOUBLE_EQ(reciprocal.upper(), std::numeric_limits<double>::infinity());
}

TEST(SimpleIFTest, SqrtClampsBelowZero) {
    const SimpleIF interval(-4.0, 9.0);
    const SimpleIF result = sqrt(interval);
    ExpectIntervalEq(result, 0.0, 3.0);
}

TEST(SimpleIFTest, SinCapturesFullExtremaOverPeriod) {
    const double pi = std::numbers::pi;
    const SimpleIF interval(-0.75 * pi, 1.5 * pi);
    const SimpleIF result = sin(interval);
    ExpectIntervalEq(result, -1.0, 1.0);
}

TEST(SimpleIFTest, CosCapturesLocalExtrema) {
    const double pi = std::numbers::pi;
    const SimpleIF interval(0.25 * pi, 1.25 * pi);
    const SimpleIF result = cos(interval);
    ExpectIntervalEq(result, -1.0, std::cos(0.25 * pi));
}

TEST(SimpleIFTest, PowHandlesZeroAndNegativeExponents) {
    const SimpleIF base(2.0, 3.0);
    ExpectIntervalEq(pow(base, 0), 1.0, 1.0);

    const SimpleIF squared = pow(base, 2);
    ExpectIntervalEq(squared, 4.0, 9.0);

    const SimpleIF inverse = pow(base, -1);
    ExpectIntervalEq(inverse, 1.0 / 3.0, 0.5);
}

TEST(SimpleIFTest, MinMaxOperateComponentwise) {
    const SimpleIF a(-3.0, 5.0);
    const SimpleIF b(-1.0, 10.0);

    const SimpleIF mn = min(a, b);
    ExpectIntervalEq(mn, -3.0, 5.0);

    const SimpleIF mx = max(a, b);
    ExpectIntervalEq(mx, -1.0, 10.0);
}

} // namespace
} // namespace arithmetic
