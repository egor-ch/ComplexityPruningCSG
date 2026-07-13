#ifndef PAWEMM_SRC_WLT_CONTAINER_NODE_VISITOR_HPP
#define PAWEMM_SRC_WLT_CONTAINER_NODE_VISITOR_HPP

#include <concepts>    // for derived_from
#include <type_traits> // for remove_reference

#include "wlt/container/node_decoration.hpp" // for DecoratedNodeInvocable

namespace wlt {

namespace node {

/// Base class for objects marking new nodes.
struct IntrusiveVisitor {};

/// Base class for objects never marking new nodes.
struct NonIntrusiveVisitor {};

} // namespace node

/// Specifies that an object of a type can mark new nodes when it is invoked.
template<class F>
concept IntrusiveNodeVisitor =
    std::derived_from<std::remove_reference_t<F>, node::IntrusiveVisitor>;

/// Specifies that an object of a type never marks new nodes when it is invoked.
template<class F>
concept NonIntrusiveNodeVisitor =
    std::derived_from<std::remove_reference_t<F>, node::NonIntrusiveVisitor>;

/// Visitor invocable with a node and/or its decorations.
template<class F, int dim>
concept DecoratedNodeVisitor =
    DecoratedNodeInvocable<F, dim> && (IntrusiveNodeVisitor<F> || NonIntrusiveNodeVisitor<F>);

} // namespace wlt

#endif // PAWEMM_SRC_WLT_CONTAINER_NODE_VISITOR_HPP
