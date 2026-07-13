#ifndef PAWEMM_SRC_UTIL_YAML_SERIALIZATION_HPP
#define PAWEMM_SRC_UTIL_YAML_SERIALIZATION_HPP

#include <algorithm> // for for_each
#include <cstddef>   // for size_t
#include <deque>     // for deque
#include <vector>    // for vector

#include "util/eigen_plugins.hpp" // IWYU pragma: keep
#include <Eigen/Core>             // for Index, Matrix // IWYU pragma: export

#include <yaml-cpp/yaml.h> // for Node, convert

namespace YAML {

// IWYU pragma: no_forward_declare YAML::convert
template<class T, int rows, int cols>
struct convert<Eigen::Matrix<T, rows, cols>> {
    static Node encode(const Eigen::Matrix<T, rows, cols>& matrix) {
        Node yaml(NodeType::Sequence);
        std::ranges::for_each(matrix.reshaped(), [&](const auto& value) { yaml.push_back(value); });
        return yaml;
    }

    // cppcheck-suppress constParameterReference
    static bool decode(const Node& yaml, Eigen::Matrix<T, rows, cols>& matrix) {
        if (rows * cols != static_cast<int>(yaml.size())) {
            return false;
        }
        const auto yaml_vec = yaml.as<std::vector<YAML::Node>>();
        for (auto i = 0; i < rows * cols; i++) {
            matrix(i % rows, i / rows) = yaml_vec[static_cast<std::size_t>(i)].as<T>();
        }
        return true;
    }
};

template<class T, class Allocator>
struct convert<std::deque<T, Allocator>> {
    static Node encode(const std::deque<T, Allocator>& deque) {
        Node yaml(NodeType::Sequence);
        std::ranges::for_each(deque, [&](const auto& value) { yaml.push_back(value); });
        return yaml;
    }

    static bool decode(const Node& yaml, std::deque<T, Allocator>& deque) {
        deque.clear();
        std::ranges::for_each(
            yaml, [&](const auto& elem) { deque.push_back(elem.template as<T>()); });
        return true;
    }
};

} // namespace YAML

#endif // PAWEMM_SRC_UTIL_YAML_SERIALIZATION_HPP
