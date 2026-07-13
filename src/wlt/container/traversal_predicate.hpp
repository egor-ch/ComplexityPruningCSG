#ifndef PAWEMM_SRC_WLT_CONTAINER_TRAVERSAL_PREDICATE_HPP
#define PAWEMM_SRC_WLT_CONTAINER_TRAVERSAL_PREDICATE_HPP

#include "wlt/container/node_decoration.hpp"   // for DecoratedNodePredicate
#include "wlt/container/traversal_limiter.hpp" // for HasTraversalLimiter

namespace wlt {

/**
 * \brief Specifies that an object of a type can be used to determine nodes visited during data
 * structure traversal.
 */
template<class T, int dim>
concept TraversalPredicate = DecoratedNodePredicate<T, dim> || HasTraversalLimiter<T, dim>;

} // namespace wlt

#endif // PAWEMM_SRC_WLT_CONTAINER_TRAVERSAL_PREDICATE_HPP
