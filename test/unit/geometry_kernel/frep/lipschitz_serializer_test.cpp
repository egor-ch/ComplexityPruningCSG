#include <filesystem>
#include <fstream>
#include <numeric>
#include <vector>

#include <gtest/gtest.h>

#include "geometry_kernel/frep/lipschitz_serializer.hpp"

namespace geometry_kernel::lipschitz {

namespace {

std::filesystem::path write_temp_scene(const std::string& json) {
    auto path = std::filesystem::temp_directory_path() / "lp_scene_serializer_test.json";
    std::ofstream out(path);
    out << json;
    out.close();
    return path;
}

template<class RetT>
RetT evaluate_at(const FRepExpression<RetT, 3>& expr, const XYZ<RetT, 3>& point) {
    auto rpn = expr.rpn();
    std::vector<uint32_t> indices(rpn.size());
    std::iota(indices.begin(), indices.end(), 0U);
    return expr.eval_optimal(point, indices);
}

} // namespace

TEST(LipschitzSerializerTest, DeserializeSimpleUnion) {
    using RetT = double;

    const std::string json = R"JSON(
{
    "aabb_min": [ -2.0, -2.0, -2.0 ],
    "aabb_max": [  2.0,  2.0,  2.0 ],
    "nodeType": "binaryOperator",
    "blendMode": "union",
    "blendRadius": 0.0,
    "matrix": [
        1.0, 0.0, 0.0, 0.0,
        0.0, 1.0, 0.0, 0.0,
        0.0, 0.0, 1.0, 0.0
    ],
    "leftChild": {
        "nodeType": "primitive",
        "primitiveType": "sphere",
        "radius": 1.0,
        "matrix": [
            1.0, 0.0, 0.0, -0.5,
            0.0, 1.0, 0.0,  0.0,
            0.0, 0.0, 1.0,  0.0
        ]
    },
    "rightChild": {
        "nodeType": "primitive",
        "primitiveType": "box",
        "sides": [ 0.6, 0.6, 0.6 ],
        "matrix": [
            1.0, 0.0, 0.0, 0.5,
            0.0, 1.0, 0.0, 0.0,
            0.0, 0.0, 1.0, 0.0
        ]
    }
}
)JSON";

    const auto scene_path = write_temp_scene(json);

    auto scene = deserialize_scene<RetT>(scene_path);

    std::filesystem::remove(scene_path);

    ASSERT_EQ(decltype(scene)::dim, 3);
    EXPECT_NEAR(scene.domain(0).lower(), -2.0, 1e-12);
    EXPECT_NEAR(scene.domain(0).upper(), 2.0, 1e-12);
    EXPECT_NEAR(scene.domain(1).lower(), -2.0, 1e-12);
    EXPECT_NEAR(scene.domain(1).upper(), 2.0, 1e-12);
    EXPECT_NEAR(scene.domain(2).lower(), -2.0, 1e-12);
    EXPECT_NEAR(scene.domain(2).upper(), 2.0, 1e-12);

    // Point close to union center should be inside
    EXPECT_GT(evaluate_at(scene.expression, XYZ<RetT, 3>{0.25, 0.0, 0.0}), 0.0);

    // Far point should be outside
    EXPECT_LT(evaluate_at(scene.expression, XYZ<RetT, 3>{1.8, 0.0, 0.0}), 0.0);
}

TEST(LipschitzSerializerTest, DeserializeCone) {
    using RetT = double;

    const std::string json = R"JSON(
{
    "aabb_min": [ -1.0, -1.0, -1.0 ],
    "aabb_max": [  1.0,  1.0,  1.0 ],
    "nodeType": "primitive",
    "primitiveType": "cone",
    "radius": 0.5,
    "height": 1.0,
    "round_x": 0.0,
    "round_y": 0.0,
    "matrix": [
        1.0, 0.0, 0.0, 0.0,
        0.0, 1.0, 0.0, 0.0,
        0.0, 0.0, 1.0, 0.0
    ]
}
)JSON";

    const auto scene_path = write_temp_scene(json);
    auto scene = deserialize_scene<RetT>(scene_path);
    std::filesystem::remove(scene_path);

    ASSERT_EQ(decltype(scene)::dim, 3);

    // Apex at y = +0.5, base at y = -0.5.
    EXPECT_GT(evaluate_at(scene.expression, XYZ<RetT, 3>{0.0, -0.25, 0.0}), 0.0);
    EXPECT_LT(evaluate_at(scene.expression, XYZ<RetT, 3>{0.0, -0.75, 0.0}), 0.0);
    EXPECT_LT(evaluate_at(scene.expression, XYZ<RetT, 3>{0.6, -0.5, 0.0}), 0.0);
}

} // namespace geometry_kernel::lipschitz
