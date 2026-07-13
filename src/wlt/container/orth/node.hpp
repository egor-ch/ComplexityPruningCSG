#ifndef PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_HPP
#define PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_HPP

#include <array>   // for array
#include <atomic>  // for atomic, relaxed
#include <cstddef> // for size_t

#include <yaml-cpp/yaml.h> // for Node, convert

#include "wlt/container/node.hpp" // for State

namespace wlt {

/// Orthtree node.
template<int dim>
struct OrthNode : public VoxelNode<dim> {
    /// Constructs a node with default state and no children.
    OrthNode() = default;

    /// Constructs a node with a specific state and no children.
    /**
     * \param node_state Assigned state.
     */
    explicit OrthNode(node::State node_state) : VoxelNode<dim>{node_state} {}

    /// Number of children.
    static constexpr std::size_t n_children = 1 << unsigned{dim};

    /// Flag for removed nodes.
    bool removed = false;

    /// Pointers to the node children.
    std::array<std::atomic<OrthNode*>, n_children> children = {};
};

template<int dim>
// NOLINTNEXTLINE(misc-no-recursion)
bool operator==(const OrthNode<dim>& lhs, const OrthNode<dim>& rhs) {
    bool result = static_cast<const VoxelNode<dim>&>(lhs) == static_cast<const VoxelNode<dim>&>(rhs);
    for (std::size_t i = 0; result && (i < OrthNode<dim>::n_children); i++) {
        auto child1 = lhs.children[i].load(std::memory_order::relaxed);
        auto child2 = rhs.children[i].load(std::memory_order::relaxed);
        result = (!child1 && !child2) || (child1 && child2 && (*child1 == *child2));
    }
    return result;
}

// static_assert(sizeof(OrthNode<3>) == sizeof(void*) * (OrthNode<3>::n_children) + sizeof(VoxelNode) + 4);

} // namespace wlt

namespace YAML {
// IWYU pragma: no_forward_declare YAML::convert
// template<int dim>
// struct convert<wlt::OrthNode<dim>> {
//     static Node encode(const wlt::OrthNode<dim>& node) { return convert<wlt::Node>::encode(node); }
// };
} // namespace YAML

#endif // PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_HPP
