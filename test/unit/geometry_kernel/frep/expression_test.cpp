#include "geometry_kernel/frep/expression.hpp"

#include <gtest/gtest.h>
#include <math.h>

#include <bitset>
#include <fstream>
#include <memory>
#include <numbers>
#include <string>

// #include <boost/math/special_functions/fpclassify.hpp>

#include "arithmetic/ia/if.hpp"
#include "arithmetic/mixed_ia_revaa/mixedf.hpp"
#include "arithmetic/revaa/revaf.hpp"

namespace geometry_kernel {
namespace {

template<class T>
class ExpressionTypeTest : public testing::Test {
public:
    template<int Rows, int Cols>
    void expect_matrix_equal(
        const Eigen::Matrix<T, Rows, Cols>& expected, const Eigen::Matrix<T, Rows, Cols>& actual) {
        for (int i = 0; i < Rows; i++) {
            for (int j = 0; j < Cols; j++) {
                EXPECT_EQ(expected(i, j), actual(i, j));
            }
        }
    }

    template<int Rows, int Cols>
    void expect_matrix_equal_near(
        const Eigen::Matrix<T, Rows, Cols>& expected, const Eigen::Matrix<T, Rows, Cols>& actual) {
        for (int i = 0; i < Rows; i++) {
            for (int j = 0; j < Cols; j++) {
                EXPECT_TRUE(
                    (expected(i, j) - actual(i, j)) <= std::numeric_limits<double>::epsilon());
            }
        }
    }
};

// TODO : Write implementation of comparison operators for AAF and add here AAF type.
// using Types = ::testing::Types<double, arithmetic::IF, arithmetic::RevAF, arithmetic::MixedF>;
using Types = ::testing::Types<double, arithmetic::IF>;

TYPED_TEST_SUITE(ExpressionTypeTest, Types);

TYPED_TEST(ExpressionTypeTest, Constructors) {
    EXPECT_EQ(FRepExpression<TypeParam>().rpn().size(), 0);

    typename FRepExpression<TypeParam>::RPNSeq rpn = {
        Term<TypeParam>{CircleXY<TypeParam>(1)}, Term<TypeParam>{RectangleXY<TypeParam>(1, 1)},
        Term<TypeParam>{Union<TypeParam>()}};
    FRepExpression<TypeParam> expr(rpn);
    EXPECT_TRUE(std::holds_alternative<CircleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[0].get())));
    EXPECT_TRUE(std::holds_alternative<RectangleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[1].get())));
    EXPECT_TRUE(std::holds_alternative<Union<TypeParam>>(expr.rpn()[2].get()));

    expr = FRepExpression<TypeParam>(LemniscateBernoulli<TypeParam>(1));
    EXPECT_TRUE(std::holds_alternative<LemniscateBernoulli<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[0].get())));
}

TYPED_TEST(ExpressionTypeTest, SetTheoreticOperations) {
    FRepExpression<TypeParam> expr = CircleXY<TypeParam>(1) || RectangleXY<TypeParam>(1, 1);

    EXPECT_TRUE(std::holds_alternative<CircleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[0].get())));
    EXPECT_TRUE(std::holds_alternative<RectangleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[1].get())));
    EXPECT_TRUE(std::holds_alternative<Union<TypeParam>>(expr.rpn()[2].get()));

    expr = expr && LemniscateBernoulli<TypeParam>(1);
    EXPECT_EQ(expr.rpn().size(), 5);
    EXPECT_TRUE(std::holds_alternative<CircleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[0].get())));
    EXPECT_TRUE(std::holds_alternative<RectangleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[1].get())));
    EXPECT_TRUE(std::holds_alternative<Union<TypeParam>>(expr.rpn()[2].get()));
    EXPECT_TRUE(std::holds_alternative<LemniscateBernoulli<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[3].get())));
    EXPECT_TRUE(std::holds_alternative<Intersection<TypeParam>>(expr.rpn()[4].get()));

    expr = !expr;
    EXPECT_EQ(expr.rpn().size(), 6);
    EXPECT_TRUE(std::holds_alternative<Negation<TypeParam>>(expr.rpn()[5].get()));
}

TYPED_TEST(ExpressionTypeTest, AffineOperations) {
    FRepExpression<TypeParam> expr =
        (CircleXY<TypeParam>(1) || RectangleXY<TypeParam>(1, 1)) | TranslateBy<TypeParam>({1, 1, 0});

    CircleXY<TypeParam> circle = std::get<CircleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[0].get()));
    RectangleXY<TypeParam> rectangle = std::get<RectangleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[1].get()));
    Eigen::Matrix4<TypeParam> matrix{{1, 0, 0, -1}, {0, 1, 0, -1}, {0, 0, 1, 0}, {0, 0, 0, 1}};
    this->template expect_matrix_equal<4, 4>(circle.affine_matrix_, matrix);
    this->template expect_matrix_equal<4, 4>(rectangle.affine_matrix_, matrix);

    expr = expr | Rotate<TypeParam>({0, 0, 1}, std::numbers::pi / 2);
    matrix = Eigen::Matrix4<TypeParam>{{0, 1, 0, -1}, {-1, 0, 0, -1}, {0, 0, 1, 0}, {0, 0, 0, 1}};
    circle = std::get<CircleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[0].get()));
    rectangle = std::get<RectangleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(expr.rpn()[1].get()));
    this->template expect_matrix_equal_near<4, 4>(circle.affine_matrix_, matrix);
    this->template expect_matrix_equal_near<4, 4>(rectangle.affine_matrix_, matrix);

    expr = CircleXY<TypeParam>(1) | TranslateBy<TypeParam>({1, 1, 0});
    EXPECT_TRUE(
        expr({0, 0, 0}, expr.full_bitmask()) - (1 - sqrt(2)) <=
        std::numeric_limits<double>::epsilon());
}

TYPED_TEST(ExpressionTypeTest, Evaluation) {
    const FRepExpression<TypeParam> expr = CircleXY<TypeParam>(1) || RectangleXY<TypeParam>(1, 2);
    EXPECT_TRUE(
        expr({0, 0, 0}, {0xFFFFFFFF}) - (9 - sqrt(17) + sqrt(58 - 10 * sqrt(17))) / 4 <=
        2 * std::numeric_limits<double>::epsilon());
    EXPECT_EQ(expr({0, 0, 0}, {0}), -1);
    EXPECT_EQ(expr({0, 0, 0}, {1}), 1);
    EXPECT_TRUE(
        expr({0, 0, 0}, {2}) - (5 - sqrt(17)) / 4 <= 2 * std::numeric_limits<double>::epsilon());
}

TYPED_TEST(ExpressionTypeTest, Methods) {
    const FRepExpression<TypeParam> expr = CircleXY<TypeParam>(1) || RectangleXY<TypeParam>(1, 2);
    EXPECT_EQ(expr.full_bitmask()[0], {0xFFFFFFFF});
    EXPECT_EQ(expr.full_bitmask().size(), 1);
    EXPECT_EQ(expr.count({0}), 0);
    EXPECT_EQ(expr.count({1}), 1);
    EXPECT_EQ(expr.count({2}), 1);
    EXPECT_EQ(expr.count({3}), 2);
    EXPECT_EQ(expr.count({4}), 1);
    EXPECT_EQ(expr.count({7}), 3);
    EXPECT_EQ(expr.count({0xFFFFFFFF}), 3);
}

TYPED_TEST(ExpressionTypeTest, Pruning) {
    // TODO : Write tests, when pruning will be finished.
}

} // namespace
} // namespace geometry_kernel