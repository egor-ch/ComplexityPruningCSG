#ifndef CSGP_SRC_CONTAINER_INDEX_PREDICATE_HPP
#define CSGP_SRC_CONTAINER_INDEX_PREDICATE_HPP

#include <concepts> // for predicate

#include "container/index.hpp" // for Vector, Level

namespace wlt {

/// Predicate taking a level or a multidimensional index.
template<class F, int dim>
concept IndexPredicate = std::predicate<F, Level> || std::predicate<F, index::Vector<dim>>;

} // namespace wlt

#endif // CSGP_SRC_CONTAINER_INDEX_PREDICATE_HPP
