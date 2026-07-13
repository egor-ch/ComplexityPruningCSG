#ifndef PAWEMM_SRC_WLT_CONTAINER_FOREST_LIKE_HPP
#define PAWEMM_SRC_WLT_CONTAINER_FOREST_LIKE_HPP

#include <concepts> // same_as

#include <hpx/algorithm.hpp> // for for_each
#include <hpx/execution.hpp> // for par

#include "util/predicates.hpp" // for always

#include "wlt/container/index.hpp"               // for Int, Level, Vector
#include "wlt/container/node.hpp"                // for Node, State
#include "wlt/container/node_visitor.hpp"        // for DecoratedNodeVisitor, NonIntrusiveAction
#include "wlt/container/traversal_predicate.hpp" // for TraversalPredicate

namespace wlt {

namespace detail {

template<int dim>
struct DecoratedNodeVisitorModel : public node::NonIntrusiveVisitor {
    void operator()(Node&, Level, const index::Vector<dim>&);
};

template<int dim>
struct TraversalPredicateModel {
    bool operator()(Node&, Level, const index::Vector<dim>&);
};

static_assert(DecoratedNodeVisitor<DecoratedNodeVisitorModel<2>, 2>);
static_assert(TraversalPredicate<TraversalPredicateModel<2>, 2>);

} // namespace detail

using util::predicate::always, hpx::execution::par;

/// Traversable segmented multi-resolution data structure.
/**
 * Concurrent calls to mark() must be thread-safe.
 */
template<class T>
concept ForestLike = requires(
    const T cforest, T forest, const index::Vector<T::dim>& ijk, node::State state,
    detail::DecoratedNodeVisitorModel<T::dim> visitor,
    detail::TraversalPredicateModel<T::dim> pred) {
    { cforest.size() } -> std::same_as<index::Int>;
    { cforest.j_max() } -> std::same_as<Level>;
    { cforest[ijk] } -> std::same_as<const Node&>;
    { forest[ijk] } -> std::same_as<Node&>;
    { cforest.find(ijk) } -> std::same_as<const Node*>;
    { forest.find(ijk) } -> std::same_as<Node*>;
    { forest.mark(ijk, state) } -> std::same_as<Node&>;
    forest.trim(par);
    forest.merge(par, forest);
    forest.traverse(par, visitor);
    forest.traverse_if(par, visitor, pred);
    forest.segments(always).traverse(par, visitor);
    forest.segments(always).traverse_if(par, visitor, pred);
    hpx::ranges::for_each(par, forest.segments(always), [](T::Segment) {});       // GCOVR_EXCL_LINE
    hpx::ranges::for_each(par, cforest.segments(always), [](T::ConstSegment) {}); // GCOVR_EXCL_LINE
};

} // namespace wlt

#endif // PAWEMM_SRC_WLT_CONTAINER_FOREST_LIKE_HPP
