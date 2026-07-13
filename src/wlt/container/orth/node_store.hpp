#ifndef PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_HPP
#define PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_HPP

#include <concepts> // for same_as
#include <cstddef>  // for size_t
#include <iterator> // for contiguous_iterator

#include "util/class_name.hpp" // for HasClassName

#include "wlt/container/node.hpp" // for State

namespace wlt {

/// Data structure for node storage.
/**
 * It must support fast insertion at the end, which never invalidates pointers or
 * references to the rest of the elements.
 */
template<class T>
concept OrthNodeStore = requires(T store, node::State state) {
    requires util::HasClassName<T>;
    requires std::default_initializable<T> && std::movable<T>;
    requires !std::contiguous_iterator<typename T::iterator>;
    requires std::input_iterator<typename T::iterator>;
    { store.size() } -> std::same_as<std::size_t>;
    { store.emplace_back() } -> std::same_as<typename T::value_type&>;
    { store.emplace_back(state) } -> std::same_as<typename T::value_type&>;
};

/// %OrthNode containers.
namespace orth_node_store {}

} // namespace wlt

#endif // PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORE_HPP
