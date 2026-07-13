#include "geometry_kernel/frep/term.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <variant>

#include "arithmetic/ia/if.hpp"
#include "arithmetic/mixed_ia_revaa/mixedf.hpp"
#include "arithmetic/revaa/revaf.hpp"
#include "geometry_kernel/frep/primitives.hpp"

namespace geometry_kernel {
namespace {

template<class T>
class TermTypeTest : public testing::Test {};

// TODO : Write implementation of comparison operators for AAF and add here AAF type.
using Types = ::testing::Types<double, arithmetic::IF, arithmetic::RevAF, arithmetic::MixedF>;

TYPED_TEST_SUITE(TermTypeTest, Types);

TYPED_TEST(TermTypeTest, ConstructorsPrimitives) {
    const Term<TypeParam> t1(CircleXY<TypeParam>(1));
    EXPECT_TRUE(std::holds_alternative<typename Term<TypeParam>::FRepPrimitive>(t1.get()));
    EXPECT_TRUE(std::holds_alternative<CircleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(t1.get())));

    const Term<TypeParam> t2(RectangleXY<TypeParam>(1, 1));
    EXPECT_TRUE(std::holds_alternative<typename Term<TypeParam>::FRepPrimitive>(t2.get()));
    EXPECT_TRUE(std::holds_alternative<RectangleXY<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(t2.get())));

    const Term<TypeParam> t3(LemniscateBernoulli<TypeParam>(1));
    EXPECT_TRUE(std::holds_alternative<typename Term<TypeParam>::FRepPrimitive>(t3.get()));
    EXPECT_TRUE(std::holds_alternative<LemniscateBernoulli<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(t3.get())));

    const Term<TypeParam> t4(CassiniOval<TypeParam>(1, 1));
    EXPECT_TRUE(std::holds_alternative<typename Term<TypeParam>::FRepPrimitive>(t4.get()));
    EXPECT_TRUE(std::holds_alternative<CassiniOval<TypeParam>>(
        std::get<typename Term<TypeParam>::FRepPrimitive>(t4.get())));
}

TYPED_TEST(TermTypeTest, ConstructorsOperations) {
    const Term<TypeParam> t1(Union<TypeParam>{});
    EXPECT_TRUE(std::holds_alternative<Union<TypeParam>>(t1.get()));
    const Term<TypeParam> t2(Intersection<TypeParam>{});
    EXPECT_TRUE(std::holds_alternative<Intersection<TypeParam>>(t2.get()));
    const Term<TypeParam> t3(Negation<TypeParam>{});
    EXPECT_TRUE(std::holds_alternative<Negation<TypeParam>>(t3.get()));
}
} // namespace
} // namespace geometry_kernel