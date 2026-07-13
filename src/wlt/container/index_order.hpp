#ifndef PAWEMM_SRC_WLT_CONTAINER_INDEX_ORDER_HPP
#define PAWEMM_SRC_WLT_CONTAINER_INDEX_ORDER_HPP

#include <concepts> // for same_as, constructible_from

#include "util/class_name.hpp" // for HasClassName

#include "wlt/container/index.hpp" // for Vector, Int

namespace wlt {

/// Mappings of multidimensional indexes to one-dimensional.
namespace index_order {}

/// Index ordering algorithm.
template<class T>
concept IndexOrder = requires(T order, index::Vector<T::dim>& ivec, index::Int index) {
    requires util::HasClassName<T>;
    requires std::constructible_from<T, index::Vector<T::dim>>;
    { order.ijk2i(ivec) } -> std::same_as<index::Int>;
    { order.i2ijk(index) } -> std::same_as<index::Vector<T::dim>>;
    { T::max_valid_size() } -> std::same_as<index::Int>;
};

} // namespace wlt

#endif // PAWEMM_SRC_WLT_CONTAINER_INDEX_ORDER_HPP
