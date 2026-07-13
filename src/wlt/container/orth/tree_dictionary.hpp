#ifndef PAWEMM_SRC_WLT_CONTAINER_ORTH_TREE_DICTIONARY_HPP
#define PAWEMM_SRC_WLT_CONTAINER_ORTH_TREE_DICTIONARY_HPP

#include <concepts> // for same_as
#include <map>      // for map
#include <memory>   // for shared_ptr
#include <ranges>   // for forward_range, sized_range

#include "util/class_name.hpp" // for class_name

#include "wlt/container/index.hpp" // for Int

#include "tree.hpp" // for OrthTree // IWYU pragma: keep

namespace wlt {

/// Data structure for tree storage and access.
/**
 * It must support fast insertion, which never invalidates iterators.
 */
template<class T>
concept OrthTreeDictionary = requires(T dictionary, T::key_type key, T::mapped_type value) {
    requires util::HasClassName<T>;
    requires std::ranges::forward_range<T> && std::ranges::sized_range<T>;
    { *(dictionary.try_emplace(key, value).first) } -> std::same_as<typename T::value_type&>;
    { *dictionary.find(key) } -> std::same_as<typename T::value_type&>;
    { dictionary.contains(key) } -> std::same_as<bool>;
    { dictionary.erase(dictionary.find(key)) } -> std::same_as<decltype(dictionary.find(key))>;
};

/// %OrthTree containers.
namespace orth_tree_dictionary {

/// Flag indicating whether a container is thread-safe.
template<OrthTreeDictionary T>
inline constexpr bool is_thread_safe = false;

/// Ordered map based on std::map.
template<int dim, template<int> class Container>
using StdMap = std::map<index::Int, std::shared_ptr<OrthTree<dim, Container>>>;

} // namespace orth_tree_dictionary

} // namespace wlt

namespace util {

template<int dim, template<int> class Container>
struct ClassName<wlt::orth_tree_dictionary::StdMap<dim, Container>> {
    auto operator()() const { return "std::map"; }
};

} // namespace util

#endif // PAWEMM_SRC_WLT_CONTAINER_ORTH_TREE_DICTIONARY_HPP
