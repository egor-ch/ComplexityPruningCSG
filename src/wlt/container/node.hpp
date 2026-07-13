#ifndef PAWEMM_SRC_WLT_CONTAINER_NODE_HPP
#define PAWEMM_SRC_WLT_CONTAINER_NODE_HPP

#include <atomic>    // for memory_order_relaxed
#include <bitset>    // for bitset
#include <cstddef>   // for size_t
#include <stdexcept> // for invalid_argument
#include <string>    // for stoi, string

#include <yaml-cpp/yaml.h> // for Node, convert

#include "util/atomic_bitset.hpp" // for AtomicBitset

#include "wlt/container/index.hpp" // for Level

namespace wlt {

/// %Node properties.
namespace node {

/// Maximum number of bits for node state specification.
inline constexpr std::size_t n_bits = 8;

/// %Node state.
using State = std::bitset<n_bits>;

/// Atomic node state.
using AtomicState = util::AtomicBitset<unsigned char, std::memory_order_relaxed>;

static_assert(AtomicState::is_compatible_v<State>);

/// Significant node.
inline constexpr State significant{1 << 0};

/// Adjacent node.
inline constexpr State adjacent{1 << 1};

/// Ghost node.
inline constexpr State ghost{1 << 2};

} // namespace node

/// Mesh point descriptor.
struct Node {
    /// %Node state.
    node::AtomicState state;

    /// Index to the field data.
    int index_field = -1;

    /// Resolution level of the solution.
    std::atomic<Level> level_field = 0;

    /**
     * \returns True if the index to the field data is set.
     */
    bool has_index_field() const noexcept { return index_field != -1; }

    friend auto operator==(const Node& lhs, const Node& rhs) {
        return lhs.state.load() == rhs.state.load() && lhs.index_field == rhs.index_field &&
               lhs.level_field.load(std::memory_order_relaxed) ==
                   rhs.level_field.load(std::memory_order_relaxed);
    }
};

template<int dim>
struct VoxelNode {
    /// %Node ijk.
    index::Vector<dim> ijk;

    /// Resolution level.
    std::atomic<Level> level = 0;

    // Compressed F-rep
    std::vector<uint32_t> bit_mask;

    // Optimized compressed F-rep
    std::vector<uint32_t> indices;

    // Indices of node parents of pruned F-rep. Used for Lipschitz pruning only
    std::vector<uint32_t> parents;

    // Used for far-field culling in Lipschitz pruning only
    double far_field_value;

    // RPN length of compressed F-rep
    int rpn_length = 0;

    bool is_leaf = true;

    // bool is_bitmask = true;

    friend auto operator==(const VoxelNode& lhs, const VoxelNode& rhs) {
        return lhs.ijk.load() == rhs.ijk.load() && lhs.level.load(std::memory_order_relaxed) ==
                                                       rhs.level.load(std::memory_order_relaxed);
    }
};

} // namespace wlt

namespace YAML {

// IWYU pragma: no_forward_declare YAML::convert
template<std::size_t n_bits>
struct convert<std::bitset<n_bits>> {
    static Node encode(const std::bitset<n_bits>& bitset) {
        return Node(std::stoi(bitset.to_string()));
    }

    static bool decode(const Node& yaml, std::bitset<n_bits>& bitset) {
        auto str = yaml.as<std::string>();
        if (str.size() > n_bits) {
            throw std::invalid_argument("State must not exceed maximum number of bits.");
        }
        bitset = std::bitset<n_bits>(str);
        return true;
    }
};

template<>
struct convert<wlt::Node> {
    static Node encode(const wlt::Node& node) {
        Node yaml;
        yaml["state"] = node.state;
        yaml["index_field"] = node.index_field;
        yaml["level_field"] = node.level_field.load(std::memory_order_relaxed);
        return yaml;
    }
};

} // namespace YAML

#endif // PAWEMM_SRC_WLT_CONTAINER_NODE_HPP
