#include "geometry_kernel/frep/primitives.hpp"

#include <gtest/gtest.h>

#include <cmath>

#include "arithmetic/ia/if.hpp"
#include "arithmetic/mixed_ia_revaa/mixedf.hpp"
#include "arithmetic/revaa/revaf.hpp"

namespace geometry_kernel {
namespace {

template<class T>
class PrimitivesTypeTest : public testing::Test {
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
};

// TODO : Write implementation of comparison operators for AAF and add here AAF type.
using Types = ::testing::Types<double, arithmetic::IF, arithmetic::RevAF, arithmetic::MixedF>;

TYPED_TEST_SUITE(PrimitivesTypeTest, Types);

TYPED_TEST(PrimitivesTypeTest, Primitive) {
    const Eigen::Matrix4<TypeParam> matrix{
        {1, 0, 0, -1}, {0, 1, 0, -1}, {0, 0, 1, 0}, {0, 0, 0, 1}};
    const Primitive<TypeParam> primitive({1, 1, 0}, Eigen::Matrix3<TypeParam>::Identity());
    this->template expect_matrix_equal<4, 4>(primitive.affine_matrix_, matrix);
    const XYZ<TypeParam> vec{{0, 0, 1}};
    EXPECT_EQ(primitive.affine_transform({1, 1, 1}), vec);
}

TYPED_TEST(PrimitivesTypeTest, Constructors) {
    const CircleXY<TypeParam> c{1};
    EXPECT_EQ(c.radius_, 1);
    this->template expect_matrix_equal<4, 4>(
        c.affine_matrix_, Eigen::Matrix4<TypeParam>::Identity());
    const RectangleXY<TypeParam> r{1, 2};
    EXPECT_EQ(r.x_side_, 1);
    EXPECT_EQ(r.y_side_, 2);
    const LemniscateBernoulli<TypeParam> lb{1};
    EXPECT_EQ(lb.par_, 1);
    const CassiniOval<TypeParam> co{1, 2};
    EXPECT_EQ(co.a_, 1);
    EXPECT_EQ(co.b_, 2);
}

TYPED_TEST(PrimitivesTypeTest, Evaluation) {
    const CircleXY<TypeParam> c{1};
    EXPECT_EQ(c({1, 0, 0}), 0);
    EXPECT_EQ(c({0, 0, 0}), 1);
    const RectangleXY<TypeParam> r{1, 2};
    EXPECT_EQ(r({0.5, 1., 0}), 0);
    EXPECT_EQ(r({0, 1., 0}), 0);
    EXPECT_TRUE(r({0, 0, 0}) - (5 - sqrt(17)) / 4 <= std::numeric_limits<double>::epsilon());
    const Eigen::Matrix3<TypeParam> transform_matrix{{0, -1, 0}, {1, 0, 0}, {0, 0, 1}};
    const RectangleXY<TypeParam> rt{1, 2, {1, 1, 0}, transform_matrix};
    EXPECT_EQ(rt({2, 1.5, 0}), 0);
    const LemniscateBernoulli<TypeParam> lb{1};
    EXPECT_EQ(lb({0, 0, 0}), 0);
    EXPECT_EQ(lb({1, 1, 0}), -4);
    EXPECT_EQ(lb({1, 0, 0}), 0);
    const CassiniOval<TypeParam> co{1, 2};
    EXPECT_EQ(co({0, 0, 0}), 15);
    EXPECT_EQ(co({1, 1, 0}), 11);
    EXPECT_EQ(co({1, 0, 0}), 16);
}

} // namespace
} // namespace geometry_kernel