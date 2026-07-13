#ifndef PAWEMM_SRC_WLT_CONTAINER_TRAVERSAL_LIMITER_HPP
#define PAWEMM_SRC_WLT_CONTAINER_TRAVERSAL_LIMITER_HPP

#include <utility> // for forward

#include "util/predicates.hpp" // for always

#include "wlt/container/index_predicate.hpp" // for IndexPredicate

namespace wlt {

/// Specifies that a traversal limiter is defined for a type.
template<class T, int dim>
concept HasTraversalLimiter = requires(T obj) {
    { obj.traversal_limiter() } -> IndexPredicate<dim>;
};

/// Extract the traversal limiter from an object, if present.
/**
 * \param obj Object optionally storing a traversal limiter.
 * \returns Traversal limiter if it exists and an always-true predicate otherwise.
 */
template<class T, int dim = 0>
auto traversal_limiter(T&& obj) {
    if constexpr (HasTraversalLimiter<T, dim>) {
        return std::forward<T>(obj).traversal_limiter();
    } else {
        return util::predicate::always;
    }
}

} // namespace wlt

#endif // PAWEMM_SRC_WLT_CONTAINER_TRAVERSAL_LIMITER_HPP
