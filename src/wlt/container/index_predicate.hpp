#ifndef PAWEMM_SRC_WLT_CONTAINER_INDEX_PREDICATE_HPP
#define PAWEMM_SRC_WLT_CONTAINER_INDEX_PREDICATE_HPP

#include <concepts> // for predicate

#include "wlt/container/index.hpp" // for Vector, Level

namespace wlt {

/// Predicate taking a level or a multidimensional index.
template<class F, int dim>
concept IndexPredicate = std::predicate<F, Level> || std::predicate<F, index::Vector<dim>>;

} // namespace wlt

#endif // PAWEMM_SRC_WLT_CONTAINER_INDEX_PREDICATE_HPP
