#ifndef SAFREP_SRC_GEOMETRY_KERNEL_FREP_LIPSCHITZ_SERIALIZER_HPP
#define SAFREP_SRC_GEOMETRY_KERNEL_FREP_LIPSCHITZ_SERIALIZER_HPP

#include <array>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <Eigen/Dense>

#include "geometry_kernel/frep/composite_shapes.hpp"
#include "geometry_kernel/frep/expression.hpp"
#include "geometry_kernel/spatial/spatial_params.hpp"

namespace geometry_kernel::lipschitz {

namespace detail {

inline boost::property_tree::ptree load_json_tree(const std::filesystem::path& path) {
    boost::property_tree::ptree tree;
    boost::property_tree::read_json(path.string(), tree);
    return tree;
}

inline Eigen::Matrix4d parse_affine_matrix(const boost::property_tree::ptree& node) {
    Eigen::Matrix4d matrix = Eigen::Matrix4d::Identity();

    if (auto matrix_child = node.get_child_optional("matrix")) {
        std::array<double, 16> values{};
        values.fill(0.0);

        size_t idx = 0;
        for (const auto& entry : *matrix_child) {
            if (idx >= values.size()) {
                break;
            }
            values[idx++] = entry.second.get_value<double>();
        }

        if (idx != 12 && idx != 16) {
            throw std::runtime_error("Expected 12 or 16 values in Lipschitz matrix array");
        }

        if (idx == 12) {
            // Stored as 3x4 in column-major order. Expand to 4x4 with final row 0 0 0 1
            values[12] = 0.0;
            values[13] = 0.0;
            values[14] = 0.0;
            values[15] = 1.0;
        }

        for (int row = 0; row < 4; ++row) {
            for (int col = 0; col < 4; ++col) {
                matrix(row, col) = values[static_cast<size_t>(row * 4 + col)];
            }
        }
    }

    return matrix;
}

inline std::optional<Material> parse_material(const boost::property_tree::ptree& node) {
    Material material{};
    bool has_data = false;

    if (auto color_child = node.get_child_optional("color")) {
        std::array<double, 3> color_values{};
        size_t idx = 0;
        for (const auto& entry : *color_child) {
            if (idx >= color_values.size()) {
                break;
            }
            color_values[idx++] = entry.second.get_value<double>();
        }

        if (idx != color_values.size()) {
            throw std::runtime_error("Lipschitz primitive color requires exactly 3 values");
        }

        material.color_base = Color(color_values[0], color_values[1], color_values[2]);
        // material.color_spec = material.color_base;
        has_data = true;
    }

    if (!has_data) {
        return std::nullopt;
    }

    return material;
}

template<class RetT>
Eigen::Matrix<RetT, 4, 4> to_ret_matrix(const Eigen::Matrix4d& matrix) {
    Eigen::Matrix<RetT, 4, 4> converted;
    for (int row = 0; row < 4; ++row) {
        for (int col = 0; col < 4; ++col) {
            converted(row, col) = static_cast<RetT>(matrix(row, col));
        }
    }
    return converted;
}

template<class RetT>
FRepExpression<RetT, 3> apply_affine(FRepExpression<RetT, 3> expr, const Eigen::Matrix4d& matrix) {
    const auto affine = to_ret_matrix<RetT>(matrix);
    auto rpn = expr.rpn();
    for (auto& term : rpn) {
        if (std::holds_alternative<typename FRepExpression<RetT, 3>::FRepPrimitive>(term.get())) {
            std::visit(
                [&affine](auto& primitive) {
                    primitive.affine_matrix_ = arithmetic::interval_matrix_multiply<RetT, 4, 4, 4>(
                        primitive.affine_matrix_, affine);
                },
                std::get<typename FRepExpression<RetT, 3>::FRepPrimitive>(term.get()));
        }
    }

    return FRepExpression<RetT, 3>(std::move(rpn));
}

template<class RetT>
FRepExpression<RetT, 3> apply_material(FRepExpression<RetT, 3> expr, const Material& material) {
    auto rpn = expr.rpn();
    for (auto& term : rpn) {
        if (std::holds_alternative<typename FRepExpression<RetT, 3>::FRepPrimitive>(term.get())) {
            std::visit(
                [&material](auto& primitive) {
                    primitive.material = material;
                },
                std::get<typename FRepExpression<RetT, 3>::FRepPrimitive>(term.get()));
        }
    }

    return FRepExpression<RetT, 3>(std::move(rpn));
}

template<class RetT>
FRepExpression<RetT, 3> make_primitive_expression(
    const boost::property_tree::ptree& node, const Eigen::Matrix4d& accumulated) {
    const std::string primitive_type = node.get<std::string>("primitiveType");
    const auto material = parse_material(node);

    auto finalize_primitive = [&](FRepExpression<RetT, 3> primitive_expr) {
        primitive_expr = apply_affine<RetT>(std::move(primitive_expr), accumulated);
        if (material) {
            primitive_expr = apply_material<RetT>(std::move(primitive_expr), *material);
        }
        return primitive_expr;
    };

    if (primitive_type == "sphere") {
        const double radius = node.get<double>("radius");
        return finalize_primitive(FRepExpression<RetT, 3>(Sphere<RetT, 3>(radius)));
    }

    if (primitive_type == "box") {
        const auto& sides_node = node.get_child("sides");
        std::array<double, 3> half_sizes{};
        size_t idx = 0;
        for (const auto& entry : sides_node) {
            if (idx >= half_sizes.size()) {
                break;
            }
            half_sizes[idx++] = entry.second.get_value<double>();
        }
        if (idx != half_sizes.size()) {
            throw std::runtime_error("Box primitive is missing side lengths");
        }

        auto primitive_expr = Box<RetT, 3>(half_sizes[0], half_sizes[1], half_sizes[2])();
        return finalize_primitive(std::move(primitive_expr));
    }

    if (primitive_type == "cylinder") {
        const double radius = node.get<double>("radius");
        const double height = node.get<double>("height");
        auto primitive_expr = CylinderZ<RetT, 3>(radius, height)();
        return finalize_primitive(std::move(primitive_expr));
    }

    // Old slant-plane + bottom-cap Cone (kept for future reference).
    if (primitive_type == "cone") {
        const double radius = node.get<double>("radius");
        const double height = node.get<double>("height");
        if (height <= 0.0) {
            throw std::runtime_error("Cone primitive requires positive height");
        }
    
        const double half_height = height / 2.0;
        const RetT sin_a = RetT{height / sqrt(height * height + radius * radius)};
        const RetT cos_a = RetT{radius / sqrt(height * height + radius * radius)};
    
        auto cone_body = FRepExpression<RetT, 3>(Implicit<RetT, 3>([=](const XYZ<RetT, 3>& p) {
            const RetT q = sqrt(p.x() * p.x() + p.z() * p.z());
            return -sin_a * q - cos_a * p.y();
        }));
    
        XYZ<RetT, 3> bottom_origin = XYZ<RetT, 3>::Zero();
        bottom_origin.y() = RetT{-half_height};
    
        auto bottom_cap =
            FRepExpression<RetT, 3>(HalfSpace<RetT, 3>({0.0, 1.0, 0.0}, bottom_origin));
    
        auto primitive_expr = (cone_body | TranslateBy<RetT>({0, RetT{half_height}, 0})) && bottom_cap;
        return finalize_primitive(std::move(primitive_expr));
    }

    // Cone defined via Inigo Quilez's exact cone SDF:
    //     float sdCone(vec3 p, vec2 c, float h) {
    //         vec2 q = h*vec2(c.x/c.y,-1.0);
    //         vec2 w = vec2(length(p.xz), p.y);
    //         vec2 a = w - q*clamp(dot(w,q)/dot(q,q), 0.0, 1.0);
    //         vec2 b = w - q*vec2(clamp(w.x/q.x, 0.0, 1.0), 1.0);
    //         float k = sign(q.y);
    //         float d = min(dot(a,a), dot(b,b));
    //         float s = max(k*(w.x*q.y - w.y*q.x), k*(w.y - q.y));
    //         return sqrt(d)*sign(s);
    //     }
    // With c = (sin(angle), cos(angle)) where tan(angle) = radius/height, q = (radius, -height),
    // so k = sign(-height) = -1. The SDF is negated since F-Rep convention is f > 0 inside.
    // The local cone has apex at y = 0 and base at y = -height; translate up by half_height to
    // center it (apex at +half_height, base at -half_height).
    // if (primitive_type == "cone") {
    //     const double radius = node.get<double>("radius");
    //     const double height = node.get<double>("height");
    //     if (height <= 0.0) {
    //         throw std::runtime_error("Cone primitive requires positive height");
    //     }

    //     const double half_height = height / 2.0;
    //     const double q_x_val = radius;
    //     const double q_y_val = -height;
    //     const double inv_dot_qq_val = 1.0 / (radius * radius + height * height);

    //     auto sdf = [=](const XYZ<RetT, 3>& pos) -> RetT {
    //         const RetT zero{0};
    //         const RetT one{1};
    //         const RetT q_x{q_x_val};
    //         const RetT q_y{q_y_val};
    //         const RetT inv_dot_qq{inv_dot_qq_val};

    //         const RetT w_x = sqrt(pos.x() * pos.x() + pos.z() * pos.z());
    //         const RetT w_y = pos.y();

    //         const RetT t_a = max(zero, min(one, (w_x * q_x + w_y * q_y) * inv_dot_qq));
    //         const RetT a_x = w_x - q_x * t_a;
    //         const RetT a_y = w_y - q_y * t_a;

    //         const RetT t_b = max(zero, min(one, w_x / q_x));
    //         const RetT b_x = w_x - q_x * t_b;
    //         const RetT b_y = w_y - q_y;

    //         const RetT d_val = min(a_x * a_x + a_y * a_y, b_x * b_x + b_y * b_y);
    //         const RetT s_val = max(w_y * q_x - w_x * q_y, q_y - w_y);

    //         return -sqrt(d_val) * sign(s_val);
    //     };

    //     auto primitive_expr = FRepExpression<RetT, 3>(Implicit<RetT, 3>(sdf));
    //     primitive_expr = primitive_expr | TranslateBy<RetT>({0, RetT{half_height}, 0});
    //     return finalize_primitive(std::move(primitive_expr));
    // }

    throw std::runtime_error("Unsupported Lipschitz primitive: " + primitive_type);
}

template<class RetT>
FRepExpression<RetT, 3> parse_node(
    const boost::property_tree::ptree& node, const Eigen::Matrix4d& parent_matrix) {
    const Eigen::Matrix4d node_matrix = parse_affine_matrix(node);
    const Eigen::Matrix4d accumulated = parent_matrix * node_matrix;
    const std::string node_type = node.get<std::string>("nodeType");

    if (node_type == "primitive") {
        return make_primitive_expression<RetT>(node, accumulated);
    }

    if (node_type == "binaryOperator") {
        const auto& left_child = node.get_child("leftChild");
        const auto& right_child = node.get_child("rightChild");
        const std::string op = node.get<std::string>("blendMode");

        auto left_expr = parse_node<RetT>(left_child, accumulated);
        auto right_expr = parse_node<RetT>(right_child, accumulated);

        if (op == "union") {
            return left_expr || right_expr;
        }
        if (op == "inter") {
            return left_expr && right_expr;
        }
        if (op == "sub") {
            return left_expr && !right_expr;
        }

        throw std::runtime_error("Unsupported Lipschitz binary operator: " + op);
    }

    throw std::runtime_error("Unsupported Lipschitz node type: " + node_type);
}

} // namespace detail

template<class RetT>
struct Scene {
    static constexpr int dim = 3;
    Domain<dim> domain;
    FRepExpression<RetT, dim> expression;
};

template<class RetT>
Scene<RetT> deserialize_scene(const std::filesystem::path& json_path) {
    if (!std::filesystem::exists(json_path)) {
        throw std::runtime_error("Lipschitz JSON file does not exist: " + json_path.string());
    }

    const auto tree = detail::load_json_tree(json_path);

    auto get_interval = [](const boost::property_tree::ptree& arr, size_t idx) {
        auto it = arr.begin();
        std::advance(it, static_cast<long>(idx));
        return it->second.get_value<double>();
    };

    const auto& min_arr = tree.get_child("aabb_min");
    const auto& max_arr = tree.get_child("aabb_max");

    Scene<RetT> scene;
    for (int axis = 0; axis < Scene<RetT>::dim; ++axis) {
        const double low = get_interval(min_arr, static_cast<size_t>(axis));
        const double high = get_interval(max_arr, static_cast<size_t>(axis));
        arithmetic::IntervalParams params;
        params.low = low;
        params.high = high;
        scene.domain(axis) = DomainRetT(params);
    }

    const Eigen::Matrix4d identity = Eigen::Matrix4d::Identity();
    scene.expression = detail::parse_node<RetT>(tree, identity);

    return scene;
}

} // namespace geometry_kernel::lipschitz

#endif // SAFREP_SRC_GEOMETRY_KERNEL_FREP_LIPSCHITZ_SERIALIZER_HPP
