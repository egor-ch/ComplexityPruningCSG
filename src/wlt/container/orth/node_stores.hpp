#ifndef PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORES_HPP
#define PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORES_HPP

// IWYU pragma: begin_exports
#include <deque> // for deque
#include <list>  // for list

#include <boost/container/deque.hpp>   // for boost::container::deque
#include <boost/container/options.hpp> // for block_bytes, deque_options

// IWYU pragma: end_exports

#include "node.hpp"       // for OrthNode // IWYU pragma: keep
#include "node_store.hpp" // for OrthNodeStore

namespace wlt::orth_node_store {

/// Double-ended queue based on std::deque.
template<int dim>
using StdDeque = std::deque<OrthNode<dim>>;

/// Doubly-linked list based on std::list.
template<int dim>
using StdList = std::list<OrthNode<dim>>;

/// Fixed size of contiguous data chunks for a deque in bytes.
inline constexpr auto size_deque_block = 1024U;

/// Double-ended queue based on boost::container::deque.
template<int dim>
using BoostDeque = boost::container::deque<
    OrthNode<dim>, void,
    boost::container::deque_options<boost::container::block_bytes<size_deque_block>>::type>;

} // namespace wlt::orth_node_store

namespace util {

template<class>
struct ClassName;

template<int dim>
struct ClassName<wlt::orth_node_store::StdDeque<dim>> {
    auto operator()() const { return "std::deque"; }
};

template<int dim>
struct ClassName<wlt::orth_node_store::StdList<dim>> {
    auto operator()() const { return "std::list"; }
};

template<int dim>
struct ClassName<wlt::orth_node_store::BoostDeque<dim>> {
    auto operator()() const { return "boost::deque"; }
};

} // namespace util

namespace wlt {

static_assert(OrthNodeStore<orth_node_store::StdDeque<3>>);
static_assert(OrthNodeStore<orth_node_store::StdList<3>>);
static_assert(OrthNodeStore<orth_node_store::BoostDeque<3>>);

} // namespace wlt

#endif // PAWEMM_SRC_WLT_CONTAINER_ORTH_NODE_STORES_HPP
