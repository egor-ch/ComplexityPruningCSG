#ifndef PAWEMM_SRC_WLT_CONTAINER_NODE_PREDICATES_HPP
#define PAWEMM_SRC_WLT_CONTAINER_NODE_PREDICATES_HPP

#include <bitset> // for bitset

#include "util/atomic_bitset.hpp" // for operator&

#include "node.hpp" // for Node, State

namespace wlt::node {

namespace detail {
struct HasSpecificBit {
    State bit;

    bool operator()(const Node& node) const { return (node.state & bit).any(); }
};
} // namespace detail

/// Predicate returns true if the state is significant.
inline constexpr detail::HasSpecificBit is_significant{significant};

/// Predicate returns true if the state is adjacent.
inline constexpr detail::HasSpecificBit is_adjacent{adjacent};

/// Predicate returns true if the state is ghost.
inline constexpr detail::HasSpecificBit is_ghost{ghost};

} // namespace wlt::node

#endif // PAWEMM_SRC_WLT_CONTAINER_NODE_PREDICATES_HPP
